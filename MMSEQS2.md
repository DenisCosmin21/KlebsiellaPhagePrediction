# Arhitectura Algoritmului MMseqs2: De la k-meri la Clustere Genetice

Acest document explică mecanismul matematic și computațional prin care **MMseqs2** (*Many-against-Many sequence searching*) realizează gruparea (clusteringul) proteinelor omoloage la scară genomică, fără a recurge la compararea naivă „fiecare cu fiecare” ($O(N^2)$).

---

## 1. Setul de Date Demonstrativ (Toy Dataset)

Pentru a exemplifica fiecare etapă a algoritmului, considerăm o bază de date simplificată cu **4 secvențe de peptide scurte** (lungime $L = 5$ aminoacizi):

* **$P_1$ (Referință):** `M - K - V - T - L`
* **$P_2$ (Mutație conservatoare la capăt):** `M - K - V - T - I` *(Leucina $L$ a fost înlocuită cu Isoleucina $I$)*
* **$P_3$ (Divergență parțială):** `M - K - V - A - R` *(Păstrează doar prefixul $M-K-V$)*
* **$P_4$ (Secvență neînrudită):** `W - D - G - A - L` *(Complet diferită funcțional și structural)*

Aminoacizii unici prezenți în aceste secvențe sunt:
$$\mathcal{A} = \{\text{A, D, G, I, K, L, M, R, T, V, W}\}$$

---

## 2. Matricea Oficială de Substituție BLOSUM62 (Fragmentul Utilizat)

Valorile de punctaj utilizate de MMseqs2 **nu sunt generate pe loc și nu sunt inventate**. Ele provin din matricea standard internațională **BLOSUM62** (Henikoff & Henikoff, 1992), integrată în toate marile utilitare de bioinformatică (NCBI BLAST, MMseqs2, Diamond).

Fiecare căsuță $S(i, j)$ reprezintă scorul de log-odds calculat pe baza frecvențelor reale de mutație observate în natură:

$$S(i, j) = \text{round}\left( 2 \cdot \log_2 \left( \frac{q_{ij}}{p_i \cdot p_j} \right) \right)$$

### Legendă Cromatică:
* <span style="color:#16a34a; font-weight:bold;">Verde (+X)</span>: **Diagonala principală** (Identitate exactă $100\%$, conservare maximă).
* <span style="color:#d97706; font-weight:bold;">Galben / Auriu (+X)</span>: **Mutații similare conservatoare** (Similaritate biochimică tolerată în natură).
* <span style="color:#dc2626;">Roșu (-X)</span>: **Mutații incompatibile** (Diferențe radicale de sarcină/volum, penalizare).
* <span style="color:#64748b;">Gri (0)</span>: **Neutru** (Tranziție neutră statistic).

| Aminoacid | [A] | [D] | [G] | [I] | [K] | [L] | [M] | [R] | [T] | [V] | [W] |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Alanină [A]** | <span style="color:#16a34a; font-weight:bold;">+4</span> | <span style="color:#dc2626;">-2</span> | <span style="color:#64748b;">0</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#64748b;">0</span> | <span style="color:#64748b;">0</span> | <span style="color:#dc2626;">-3</span> |
| **Acid Aspartic [D]** | <span style="color:#dc2626;">-2</span> | <span style="color:#16a34a; font-weight:bold;">+6</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#dc2626;">-3</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#dc2626;">-4</span> | <span style="color:#dc2626;">-3</span> | <span style="color:#dc2626;">-2</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#dc2626;">-3</span> | <span style="color:#dc2626; font-weight:bold;">-4</span> |
| **Glicină [G]** | <span style="color:#64748b;">0</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#16a34a; font-weight:bold;">+6</span> | <span style="color:#dc2626;">-4</span> | <span style="color:#dc2626;">-2</span> | <span style="color:#dc2626;">-4</span> | <span style="color:#dc2626;">-3</span> | <span style="color:#dc2626;">-2</span> | <span style="color:#dc2626;">-2</span> | <span style="color:#dc2626;">-3</span> | <span style="color:#dc2626;">-2</span> |
| **Isoleucină [I]** | <span style="color:#dc2626;">-1</span> | <span style="color:#dc2626;">-3</span> | <span style="color:#dc2626;">-4</span> | <span style="color:#16a34a; font-weight:bold;">+4</span> | <span style="color:#dc2626;">-3</span> | <span style="color:#d97706; font-weight:bold;">+2</span> | <span style="color:#d97706; font-weight:bold;">+1</span> | <span style="color:#dc2626;">-3</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#d97706; font-weight:bold;">+3</span> | <span style="color:#dc2626;">-3</span> |
| **Lizină [K]** | <span style="color:#dc2626;">-1</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#dc2626;">-2</span> | <span style="color:#dc2626;">-3</span> | <span style="color:#16a34a; font-weight:bold;">+5</span> | <span style="color:#dc2626;">-2</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#d97706; font-weight:bold;">+2</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#dc2626;">-2</span> | <span style="color:#dc2626;">-3</span> |
| **Leucină [L]** | <span style="color:#dc2626;">-1</span> | <span style="color:#dc2626;">-4</span> | <span style="color:#dc2626;">-4</span> | <span style="color:#d97706; font-weight:bold;">+2</span> | <span style="color:#dc2626;">-2</span> | <span style="color:#16a34a; font-weight:bold;">+4</span> | <span style="color:#d97706; font-weight:bold;">+2</span> | <span style="color:#dc2626;">-2</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#d97706; font-weight:bold;">+1</span> | <span style="color:#dc2626;">-2</span> |
| **Metionină [M]** | <span style="color:#dc2626;">-1</span> | <span style="color:#dc2626;">-3</span> | <span style="color:#dc2626;">-3</span> | <span style="color:#d97706; font-weight:bold;">+1</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#d97706; font-weight:bold;">+2</span> | <span style="color:#16a34a; font-weight:bold;">+5</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#d97706; font-weight:bold;">+1</span> | <span style="color:#dc2626;">-1</span> |
| **Arginină [R]** | <span style="color:#dc2626;">-1</span> | <span style="color:#dc2626;">-2</span> | <span style="color:#dc2626;">-2</span> | <span style="color:#dc2626;">-3</span> | <span style="color:#d97706; font-weight:bold;">+2</span> | <span style="color:#dc2626;">-2</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#16a34a; font-weight:bold;">+5</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#dc2626;">-3</span> | <span style="color:#dc2626;">-3</span> |
| **Treonină [T]** | <span style="color:#64748b;">0</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#dc2626;">-2</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#16a34a; font-weight:bold;">+5</span> | <span style="color:#64748b;">0</span> | <span style="color:#dc2626;">-2</span> |
| **Valină [V]** | <span style="color:#64748b;">0</span> | <span style="color:#dc2626;">-3</span> | <span style="color:#dc2626;">-3</span> | <span style="color:#d97706; font-weight:bold;">+3</span> | <span style="color:#dc2626;">-2</span> | <span style="color:#d97706; font-weight:bold;">+1</span> | <span style="color:#d97706; font-weight:bold;">+1</span> | <span style="color:#dc2626;">-3</span> | <span style="color:#64748b;">0</span> | <span style="color:#16a34a; font-weight:bold;">+4</span> | <span style="color:#dc2626;">-3</span> |
| **Triptofan [W]** | <span style="color:#dc2626;">-3</span> | <span style="color:#dc2626; font-weight:bold;">-4</span> | <span style="color:#dc2626;">-2</span> | <span style="color:#dc2626;">-3</span> | <span style="color:#dc2626;">-3</span> | <span style="color:#dc2626;">-2</span> | <span style="color:#dc2626;">-1</span> | <span style="color:#dc2626;">-3</span> | <span style="color:#dc2626;">-2</span> | <span style="color:#dc2626;">-3</span> | <span style="color:#16a34a; font-weight:bold;">+11</span> |

---

## 3. Pasul 0: Fragmentarea în k-meri (Sliding Window)

MMseqs2 nu analizează secvențele ca un tot unitar în prima fază, ci le descompune în fragmente scurte de lungime fixă $k$, numite **k-meri**. 

Fixăm lungimea ferestrei la **$k = 3$** și un pas de translație (*step size*) de **$1$**.

### Generarea k-merilor pentru fiecare secvență:

* **Proteina $P_1$ (`M K V T L`):**
  * Fereastra 0 (pos 0): `[M K V]`
  * Fereastra 1 (pos 1): `[K V T]`
  * Fereastra 2 (pos 2): `[V T L]`
* **Proteina $P_2$ (`M K V T I`):**
  * Fereastra 0 (pos 0): `[M K V]`
  * Fereastra 1 (pos 1): `[K V T]`
  * Fereastra 2 (pos 2): `[V T I]`
* **Proteina $P_3$ (`M K V A R`):**
  * Fereastra 0 (pos 0): `[M K V]`
  * Fereastra 1 (pos 1): `[K V A]`
  * Fereastra 2 (pos 2): `[V A R]`
* **Proteina $P_4$ (`W D G A L`):**
  * Fereastra 0 (pos 0): `[W D G]`
  * Fereastra 1 (pos 1): `[D G A]`
  * Fereastra 2 (pos 2): `[G A L]`

---

## 4. Pasul 1: Construirea Indexului Inversat (Tabela Hash)

Toți k-merii generați sunt introduși într-un **index inversat** salvat în memoria RAM sub formă de tabelă hash. Cheia este șirul de $k$ aminoacizi, iar valoarea este o listă de tupluri `(ID_Proteină, Poziție)`.

### Tabela Hash de Bază (Doar k-meri Identici):

| Cheie Hash (k-mer) | Lista de apariții (Posting List) | Interpretare |
| :--- | :--- | :--- |
| **`MKV`** | `(P1, 0), (P2, 0), (P3, 0)` | **Semințe comune găsite simultan în P1, P2, P3!** |
| **`KVT`** | `(P1, 1), (P2, 1)` | **Semințe comune găsite în P1 și P2** |
| **`VTL`** | `(P1, 2)` | Unic în P1 |
| **`VTI`** | `(P2, 2)` | Unic în P2 |
| **`KVA`** | `(P3, 1)` | Unic în P3 |
| **`VAR`** | `(P3, 2)` | Unic în P3 |
| **`WDG`** | `(P4, 0)` | Unic în P4 |
| **`DGA`** | `(P4, 1)` | Unic în P4 |
| **`GAL`** | `(P4, 2)` | Unic în P4 |

### Extinderea cu k-meri Sinonimi (BLOSUM62 Generator):
MMseqs2 nu se oprește la potriviri $100\%$ identice. Pentru fiecare k-mer, calculează k-meri alternativi cu scor BLOSUM62 cumulat peste un prag $T$ (ex: $T \ge 10$):

Pentru `VTL` din $P_1$:
$$S(\text{VTL}, \text{VTI}) = S(\text{V}, \text{V}) + S(\text{T}, \text{T}) + S(\text{L}, \text{I}) = (+4) + (+5) + (+2) = \mathbf{+11} \ge 10$$

Astfel, `VTI` este mapat ca un sinonim valid al lui `VTL`, semnalând o potrivire biologică chiar dacă litera diferă.

---

## 5. Pasul 2: Filtrarea Candidaților și Verificarea pe Diagonală

Algoritmul parcurge tabela hash și identifică doar perechile care au cel puțin o cheie comună:

1. **Candidat $(P_1, P_2)$:**
   * Împart `MKV` la poziția $0 \implies \Delta = 0 - 0 = 0$.
   * Împart `KVT` la poziția $1 \implies \Delta = 1 - 1 = 0$.
   * Au cel puțin două potriviri pe aceeași diagonală ($\Delta = 0$). **Candidat admis pentru aliniere.**
2. **Candidat $(P_1, P_3)$:**
   * Împart doar `MKV` la poziția $0 \implies \Delta = 0$.
   * Nu mai au alți k-meri comuni. Rămâne candidat la limită.
3. **Candidat $(P_1, P_4)$:**
   * **Zero k-meri comuni.**
   * **Rezultat:** Perechea $(P_1, P_4)$ este aruncată instantaneu. Nu se consumă niciun ciclu de calcul pentru aliniere.

---

## 6. Pasul 3: Alinierea Locală și Criteriile de Validare

Doar perechile admise trec prin algoritmul exact de aliniere (Smith-Waterman vectorizat). Se calculează cei doi parametri cheie:

### A. Alinierea $P_1$ vs $P_2$:
```text
P1:  M  K  V  T  L
     |  |  |  |  :  (4 potriviri identice, 1 mutație similară L/I)
P2:  M  K  V  T  I
```
* **Identitate de secvență:**
  $$\text{Identitate} = \frac{\text{Potriviri identice}}{\text{Lungime aliniere}} = \frac{4}{5} = \mathbf{80\%} \quad (\ge 70\% \implies \text{VALID})$$
* **Acoperire de secvență:**
  $$\text{Acoperire} = \frac{\text{Lungime aliniere}}{\text{Lungime totală}} = \frac{5}{5} = \mathbf{100\%} \quad (\ge 80\% \implies \text{VALID})$$
* **Concluzie:** Se trasează muchie între $P_1$ și $P_2$.

### B. Alinierea $P_1$ vs $P_3$:
```text
P1:  M  K  V  T  L
     |  |  |  .  .  (3 potriviri identice, 2 nepotriviri T/A, L/R)
P3:  M  K  V  A  R
```
* **Identitate de secvență:**
  $$\text{Identitate} = \frac{3}{5} = \mathbf{60\%} \quad (< 70\% \implies \text{RESPINS})$$
* **Concluzie:** Nu se trasează muchie între $P_1$ și $P_3$.

---

## 7. Pasul 4: Graful de Similitudine și Clusteringul Greedy

Topologia rețelei rezultate este:
* Noduri: $\{P_1, P_2, P_3, P_4\}$
* Muchii: Doar conexiunea $(P_1 - P_2)$. Nodurile $P_3$ și $P_4$ rămân izolate.

MMseqs2 aplică algoritmul **Greedy Set Cover**:
1. Calculează gradul nodurilor: $\text{grad}(P_1) = 1$, $\text{grad}(P_2) = 1$, $\text{grad}(P_3) = 0$, $\text{grad}(P_4) = 0$.
2. Alege $P_1$ drept **Reprezentant (Centroid)**.
3. Formează **Clusterul 1**: $\{P_1, P_2\}$. Ambele noduri sunt marcate ca acoperite și eliminate din graf.
4. Pentru nodurile rămase izolate:
   * $P_3$ formează **Clusterul 2**: $\{P_3\}$.
   * $P_4$ formează **Clusterul 3**: $\{P_4\}$.

---

## 8. Pasul 5: Generarea Matricei Binare de Trăsături (Input CatBoost)

Rezultatul final este exportat direct sub forma unei matrici de prezență/absență ($1$ sau $0$), utilizată ca vector de trăsături pentru clasificatorul CatBoost:

| Organism / Eșantion | Proteine Conținute | Cluster 1 (`clu_001`) | Cluster 2 (`clu_002`) | Cluster 3 (`clu_003`) |
| :--- | :--- | :---: | :---: | :---: |
| **Bacterie A** | Conține $P_1$ | **1** | **0** | **0** |
| **Bacterie B** | Conține $P_2$ | **1** | **0** | **0** |
| **Bacterie C** | Conține $P_3$ | **0** | **1** | **0** |
| **Bacterie D** | Conține $P_4$ | **0** | **0** | **1** |

---

## 9. De ce este această arhitectură superioară pentru Lucrarea de Licență?

1. **Complexitate Computațională Redusă:**  
   Reduce căutarea de la $O(N^2)$ (miliarde de comparații naive) la $O(N \log N)$ prin tabela hash de k-meri și căutarea în cascadă.
2. **Filtru Fiziologic Riguros:**  
   Matricea BLOSUM62 previne eșecul cauzat de mutațiile neutre naturale, iar pragul de $70\%$ identitate elimină asocierea proteinelor cu funcții divergente.
3. **Reprezentare Binară Compactă:**  
   Transformă date genomice nestructurate de milioane de nucleotide într-un tabel numeric structurat, optim pentru arborii de decizie din CatBoost.