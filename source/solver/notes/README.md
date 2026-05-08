# Solver — Verifica formulazione paper vs codice C++

Confronto tra `paper_formula/CommunityMILP___Nature_Communication_2025.pdf`
(Appendice B, equazioni B5a–B5j) e l'implementazione in `pipeline/src/`.

## Vincoli implementati correttamente (conformi al paper)

| Eq. paper | Significato | Implementazione |
|---|---|---|
| B5b | `Σ_{j∈R_k} S^k_ij v^k_j = 0` (mass balance interno) | `MILPBuilder.cpp:231-260` `addInternalMassBalance()` |
| B5c | `Σ_r Ŝ^0_ir v_r + Σ_k Σ_j Ŝ^k_ij v^k_j = 0` (mass balance community) | `MILPBuilder.cpp:121-172` `addCommunityMassBalance()` |
| B5d | `LB^k_j x_k ≤ v^k_j ≤ UB^k_j x_k` (coupling) | `MILPBuilder.cpp:174-229` `addCouplingConstraints()` |
| B5e | `L̂B_r ≤ v_r ≤ ÛB_r` (bounds community) | `MILPBuilder.cpp:87-88` (col bounds diretti su `v_comm`) |
| B5f | `Σ_{r∈C} v_r ≥ α θ_C` (functional preservation) | `MILPBuilder.cpp:279-299` `addFunctionConstraint()` |
| B5g | `Σ_k v^k_{b_k} ≥ β θ_K` (growth preservation) | `MILPBuilder.cpp:262-277` `addGrowthConstraint()` |
| B5h | `Σ_k x_k ≥ φ` (min community size) | `MILPBuilder.cpp:301-305` `addMinSpeciesConstraint()` |
| B5i | `v^k_j ∈ ℝ` | `MILPBuilder.cpp:75` `kContinuous` |
| B5j | `x_k ∈ {0,1}` | `MILPBuilder.cpp:54-56` `kInteger`, lb=0, ub=1 |
| linearizz. `u` | `u ≥ v^k_{b_k} / ((UB^k_{b_k}+1) w_k)` | `MILPBuilder.cpp:307-342` `addObjectiveConstraints()` |

## Discrepanze rispetto al paper

### 1. BUG — Coefficiente di `u` nella funzione obiettivo

Il paper (pag. 22) afferma esplicitamente:

> *"Finally, the objective function must be changed accordingly: min Σ_k x_k + u"*

Il codice in `MILPBuilder.cpp:97` invece imposta:

```cpp
model_.lp_.col_cost_.push_back(0.5);   // dovrebbe essere 1.0 secondo il paper
```

Quindi l'obiettivo effettivamente risolto è `min Σ x_k + 0.5·u`, **non**
`min Σ x_k + u`. Questo cambia il peso del secondo termine (penalizzazione
biomassa/abbondanza) e il tie-breaking tra soluzioni con lo stesso `Σ x_k`.
La gerarchia (selezionare meno taxa è prioritario) resta comunque preservata
perché `u < 1` per costruzione.

**Stato:** lasciato com'è per scelta dell'utente. Da tenere a mente.

### 2. Normalizzazione dei pesi `w_k` (non documentata nel paper)

`DataLoader.cpp:57-63`:

```cpp
double minWeight = DBL_MAX;
for (double w : data_.weights) if (w < minWeight) minWeight = w;
if (minWeight > 1e-12) for (double& w : data_.weights) w /= minWeight;
```

Il paper definisce `w_k` come "relative abundance" (frazioni ≤ 1). Il codice
divide tutti i pesi per `min(w_k)`, portando il minimo a 1 e gli altri ≥ 1.
Probabilmente serve a garantire la proprietà rivendicata dal paper:

> *"guarantees that the resulting value is strictly less than 1"*

(senza normalizzazione, con pesi frazionari piccoli, il rapporto
`v^k_{b_k} / ((UB+1)·w_k)` può superare 1 e rompere la gerarchia
dell'obiettivo).

### 3. Bounds di `v^k_j` come `[-INF, +INF]` (osservazione minore)

`MILPBuilder.cpp:73-74` dichiara `v^k_j` con bounds infiniti; i bounds reali
sono imposti tramite il coupling (B5d) come righe esplicite. Equivalente al
paper ma ridondante (raddoppia il numero di righe).

## Mapping parametri paper → codice

| Paper | Codice | File |
|---|---|---|
| `α` (reference target production) | `data.refScfaMax` | `Config.h:33` |
| `β` (reference biomass) | `data.refGrowthMax` | `Config.h:32` |
| `θ_C` (functional threshold) | `config.reactionProductionFloor` | `Config.h:19` |
| `θ_K` / `θ_b` (growth threshold) | `config.minCommunityGrowth` | `Config.h:18` |
| `φ` (min community size) | `config.minSpeciesCount` | `Config.h:20` |
| `b_k` (biomass index) | `data.biomassIndices[k]` | `Config.h:28` |
| `w_k` | `data.weights[k]` (normalizzato) | `Config.h:30` |
| `C` (target reactions) | `data.scfaIndices` | `Config.h:29` |
