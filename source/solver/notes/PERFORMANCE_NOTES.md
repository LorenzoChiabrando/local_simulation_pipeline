# Solver — Strategie per velocizzare il MILP (HiGHS)

Note sulle possibili ottimizzazioni del solver, ordinate per impatto / facilità.
Per ogni punto: **stato attuale** (come è ora il codice) → **modifica proposta**.

Il problema è un MILP di community design con tipicamente:
- variabili binarie `x_k` (1 per taxon, |K| ≈ 5–50)
- variabili continue `v^k_j` (centinaia/migliaia per taxon × |K|)
- vincoli mass balance, coupling Big-M, growth, function

Tempi attuali osservati: 5 min – ore a seconda della dimensione della community.

---

## A. Quick wins — solo opzioni HiGHS, zero modifiche al modello

### A1. ⭐ MIP gap tollerato

**Stato attuale (`main.cpp:372-374`):**
```cpp
Highs highs;
highs.setOptionValue("time_limit", config.timeLimit);
highs.setOptionValue("presolve", "on");
```
Vengono impostati solo `time_limit` e `presolve`. Il MIP cerca quindi
**l'ottimo esatto** (gap = 0%). La parte finale del branch-and-bound
(chiusura del gap dall'1% allo 0%) è sproporzionatamente costosa: il
solver può aver già trovato l'incumbent ottimo da molto, ma continua a
provare bound migliori.

**Modifica proposta:** aggiungere
```cpp
highs.setOptionValue("mip_rel_gap", 0.01);   // 1%
```
Per un problema biologico di selezione di taxa, 1–5% di gap è
biologicamente irrilevante e taglia tipicamente **10–100×** il tempo.

---

### A2. Parallelismo

**Stato attuale:** nessuna opzione di parallelismo impostata in `main.cpp`.
HiGHS gira di default mono-thread per il MIP solver.

**Modifica proposta:**
```cpp
highs.setOptionValue("parallel", "on");
highs.setOptionValue("threads", N);    // N = core fisici disponibili
```
HiGHS ha B&B parallelo: tipicamente 2–4× su 8 core.

---

### A3. Sforzo euristiche primali

**Stato attuale:** `mip_heuristic_effort` lasciato al default (0.05 = 5%).
HiGHS spende poco tempo cercando soluzioni feasible "buone" prima/durante
il B&B.

**Modifica proposta:**
```cpp
highs.setOptionValue("mip_heuristic_effort", 0.2);   // 20%
```
Più tempo nelle euristiche primali → trova prima un buon upper bound
sull'obiettivo → taglia più rami nel B&B. Particolarmente utile quando
il rilassamento LP è lasco (cfr. B5).

---

### A4. Time limit + accettare la migliore soluzione trovata

**Stato attuale (`main.cpp:373`):** `time_limit = config.timeLimit` (default
3600 sec). La logica in `writeSolutionJson` (`main.cpp:40-51`) accetta già
soluzioni con status `kTimeLimit` o `kIterationLimit` purché feasible:
```cpp
bool statusOk = (status == HighsModelStatus::kOptimal ||
                 status == HighsModelStatus::kTimeLimit ||
                 status == HighsModelStatus::kIterationLimit);
```
Quindi la struttura per "best feasible at timeout" c'è già. Combinato con
A1 (gap tollerato) si ha una strategia robusta: termina o quando gap < 1%
o quando scade il tempo.

**Modifica proposta:** nessuna modifica strutturale, solo abbassare
`config.timeLimit` quando si vuole forzare risposte rapide e fare
affidamento sul gap.

---

## B. Modeling — modifiche al modello con grande impatto

### B5. ⭐⭐ Stringere i bounds di `v^k_j` (Big-M tightening)

**Stato attuale (`MILPBuilder.cpp:69-77`):**
```cpp
for (size_t j = 0; j < lbs.size(); ++j) {
    vars_.v[k].push_back(model_.lp_.num_col_);
    model_.lp_.col_cost_.push_back(0.0);

    model_.lp_.col_lower_.push_back(-INF);   // ← bounds infiniti
    model_.lp_.col_upper_.push_back(INF);
    model_.lp_.integrality_.push_back(HighsVarType::kContinuous);
    model_.lp_.num_col_++;
}
```
Le variabili `v^k_j` sono dichiarate con bounds di colonna `[-INF, +INF]`.
I bounds reali `[LB^k_j, UB^k_j]` vengono imposti **solo** tramite il
coupling B5d in `addCouplingConstraints()` (righe 174-229) come righe
esplicite della forma `LB·x_k - v ≤ 0` e `UB·x_k - v ≥ 0`.

**Problema:** nel **rilassamento LP** (in cui `x_k ∈ [0,1]` continuo), un
`x_k = 0.001` "abilita" già un v fino a `0.001 · UB`. Se `UB ≈ 1000`
(default tipico CobraPy), `v` può quasi raggiungere il valore reale anche
con `x` quasi nullo. Risultato: il rilassamento LP dà
`Σ x_k ≈ 0` invece dell'`Σ x_k ≥ φ` (intero) richiesto dal MIP. Gap di
rilassamento enorme → moltissimi nodi B&B prima di chiudere.

**Modifica proposta:**
1. Sostituire i bounds infiniti con i veri bounds fisici:
```cpp
model_.lp_.col_lower_.push_back(std::min(lbs[j], 0.0));
model_.lp_.col_upper_.push_back(std::max(ubs[j], 0.0));
```
(il min/max con 0 serve perché quando `x_k = 0` il coupling forza `v = 0`,
quindi il bound colonna deve includere lo 0).
Il coupling B5d resta a forzare `v = 0` quando `x_k = 0`.

2. Ancora meglio: **FVA boundary tightening preprocessing**: per ogni
reazione, risolvere una mini-FBA `min v_j` e `max v_j` soggetta al medium
e al mass balance del taxon. Spesso i bounds reali sono molto più
stretti degli `[LB, UB]` nominali.

---

### B6. Branching priority sulle `x_k`

**Stato attuale:** nessuna priorità di branching impostata. HiGHS usa la
sua euristica default (most-fractional, pseudocost, ecc.) decidendo da
solo se branchare prima sulle `x_k` o su altre variabili che diventano
frazionarie nel rilassamento (ma in realtà solo le `x_k` sono integer,
quindi questo aiuta meno di quanto sembri).

**Modifica proposta:** verificare se HiGHS espone `setBranchingPriority`
sulle binarie. In ogni caso, ridurre il numero di binarie con preprocessing
(B9, B10) ha lo stesso effetto pratico.

---

### B7. MIP start (warm start euristico)

**Stato attuale:** nessuna soluzione iniziale viene fornita ad HiGHS.
Il solver parte da zero e deve trovare la prima soluzione feasible da
solo via le euristiche primali interne.

**Modifica proposta:** prima di chiamare `highs.run()`, generare una
soluzione feasible greedy:
1. attivare tutte le `x_k = 1`;
2. risolvere il LP risultante (è solo LP, niente interi → veloce);
3. passarla via `highs.setSolution(...)` come MIP start.

Variante più sofisticata: greedy sui pesi `w_k`, spegnere taxa fino a che
i vincoli B5f/B5g sono violati, poi tornare indietro al penultimo set.

Un buon upper bound iniziale può tagliare 30-50% dei nodi del B&B.

---

### B8. Symmetry breaking

**Stato attuale:** se nel dataset ci sono taxa con GEM identici o
quasi-identici (es. due ceppi della stessa specie, o due AGORA models
che differiscono per pochissime reazioni), il MIP esplora soluzioni
permutazione l'una dell'altra. HiGHS non rileva automaticamente
simmetrie strutturali a questo livello.

**Modifica proposta:** rilevare in preprocessing taxa equivalenti (hash
delle stoichiometric matrix) e aggiungere vincoli di ordinamento
lessicografico:
```
x_a ≥ x_b   per ogni coppia (a,b) di taxa equivalenti, a < b
```

---

### B9. ⭐ Eliminazione reazioni bloccate (FVA preprocessing)

**Stato attuale:** `MILPBuilder.cpp:69-77` aggiunge una variabile `v^k_j`
per **ogni** reazione presente nei file `org{k}_lower_bounds.txt` /
`org{k}_upper_bounds.txt`. In `addInternalMassBalance()` (righe 231-260)
e `addCouplingConstraints()` (174-229) si generano i vincoli per tutte
queste variabili. Nei GEM AGORA tipicamente **30–50%** delle reazioni
sono *blocked* nel medium della community (non possono portare flusso ≠
0). Sono variabili e vincoli inutili che gravano sul solver.

**Modifica proposta:** preprocessing offline (Python, prima della pipeline
C++): per ogni taxon nel medium della community, FVA → identificare le
reazioni con `max|v_j| < ε` e rimuoverle dai file
`org{k}_*_bounds.txt`, `org{k}_stoichiometric_matrix.csv`,
`org{k}_rxns.txt`. Riduce variabili e righe drasticamente.

---

### B10. Eliminazione taxa non-vitali

**Stato attuale:** tutti i taxa nel dataset vengono inclusi come variabili
binarie `x_k`, anche se nel medium della community il taxon non riesce a
crescere (FBA su singolo taxon dà biomass = 0). Sono `x_k` "inutili": il
MIP scoprirà comunque che `x_k = 0` è ottimo per loro, ma intanto li
esplora.

**Modifica proposta:** preprocessing: per ogni taxon, FBA singolo nel
medium → se `max biomass < ε`, escludere il taxon dal dataset (oppure
fissare `x_k = 0` come bound di colonna).

---

## C. Riformulazioni architetturali

### C11. ⭐ Decomposizione gerarchica a due stadi

**Stato attuale:** l'obiettivo
```
min Σ x_k + u
```
viene risolto come MIP unico (`MILPBuilder.cpp:53` per il termine `Σ x_k`,
`MILPBuilder.cpp:97` per `u`, e i vincoli di linearizzazione di `u` in
`addObjectiveConstraints()` 307-342). Il termine `u` è già
matematicamente subordinato (`u < 1` per costruzione, vedi paper pag. 22)
quindi è un **obiettivo gerarchico mascherato da somma scalarizzata**.

**Problema:** HiGHS lo vede come un singolo MIP con tutti i vincoli di
linearizzazione attivi sempre, più peso e tutto. La struttura gerarchica
è "nascosta" e il solver non la sfrutta.

**Modifica proposta:**

**Stadio 1 (MIP più semplice):**
- obiettivo `min Σ x_k` (rimuovere `u` dall'obiettivo e i suoi vincoli);
- tutti gli altri vincoli (B5b–B5h) restano;
- soluzione: `N* = numero minimo di taxa`.

**Stadio 2 (LP puro, no MIP!):**
- aggiungere vincolo `Σ x_k ≤ N*` (o `= N*`);
- ripristinare i vincoli di linearizzazione di `u`;
- obiettivo `min u`;
- **fissare le `x_k` ai valori ottimi dello stadio 1** → diventa LP puro,
  velocissimo (millisecondi/secondi).

In alternativa, lasciare `x_k` libere nello stadio 2 con `Σ x_k ≤ N*`
mantiene flessibilità ma è ancora MIP (anche se molto più piccolo
perché molte `x_k` saranno fissate da preprocessing/propagation).

Refactor richiesto: `main.cpp` orchestra due chiamate sequenziali a
`MILPBuilder` con configurazioni diverse, oppure un nuovo metodo
`buildStage1()` / `buildStage2()`.

---

### C12. Lazy constraints sui coupling

**Stato attuale:** `addCouplingConstraints()` (`MILPBuilder.cpp:174-229`)
aggiunge `2 × |K| × |R_k|` righe — tipicamente decine di migliaia. La
maggior parte di esse non sono mai attive (i `v` sono lontani dai bound
nell'ottimo).

**Modifica proposta:** aggiungere i vincoli di coupling solo on-demand
tramite callback (lazy constraints) quando vengono violati nella
soluzione corrente del B&B. Riduce la dimensione della LP risolta a ogni
nodo. **Caveat:** il supporto callback di HiGHS è limitato rispetto a
Gurobi/CPLEX — verificare API.

---

### C13. Benders decomposition

Riformulazione completa: master con sole `x_k` + LP rilassato, sub-problemi
per-taxon che generano tagli di feasibility/optimality. Potente per
istanze enormi ma **overkill** per taglie attuali; settimane di lavoro.
Probabilmente da ignorare.

---

## D. Ordine pratico consigliato

1. **A1 + A2 + A3** — 5 minuti di codice in `main.cpp`. Spesso da solo
   dà 5–20×.
2. **B5** — modifica `addFluxVariables()` per usare bounds fisici invece
   di `±INF`. Mezz'ora di lavoro. Probabilmente il singolo intervento
   strutturale più impattante.
3. **B9** — script Python di FVA preprocessing offline. Ortogonale al
   solver C++, beneficio grosso sulla scala del problema.
4. **C11** — decomposizione a due stadi. Refactor di `main.cpp`. Da
   considerare se A+B non bastano per le community più grandi.

B6, B8, C12, C13 → diminishing returns; toccare solo se restano
istanze problematiche dopo i punti 1–4.

---

## E. Note aggiuntive

- **Gurobi / CPLEX vs HiGHS:** un solver commerciale darebbe tipicamente
  3–10× di speedup gratis sullo stesso modello. Il vincolo open-source
  esclude questa strada. HiGHS è in continuo sviluppo e gli ultimi
  release (≥ 1.7) hanno migliorato significativamente le prestazioni MIP.
- **Versione HiGHS:** verificare quale versione è linkata in
  `highs_local/`. Aggiornare a una recente può dare miglioramenti
  significativi senza modifiche al codice.
- **Profilare prima di ottimizzare:** HiGHS espone log dettagliati
  (`output_flag = on`, `log_dev_level`). Capire se il tempo va in:
  - rilassamento LP iniziale grande (→ B5, B9);
  - tanti nodi B&B (→ A1, B5, B7);
  - chiusura finale del gap (→ A1).
