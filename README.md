# Importance Sampling per la distribuzione Gaussiana Inversa

Repository della tesi di laurea triennale dedicata al campionamento dalla distribuzione **Gaussiana Inversa** $\text{IG}(\mu, \lambda)$ tramite l'algoritmo di Michael, Schucany e Haas (1976) e al suo miglioramento mediante **Importance Sampling** nel regime estremo $\lambda \ll \mu$.

La tesi completa è disponibile nel file [`tesi_Bartalucci.pdf`](tesi_Bartalucci.pdf).

## Il problema e l'approccio

Nell'algoritmo classico di Michael, Schucany e Haas (1976), a partire da una variabile $V \sim \chi^2_1$ si calcolano due radici positive $y_1 \le \mu \le y_2$ e si seleziona $y_1$ con probabilità $p_1 = \frac{\mu}{\mu + y_1}$ oppure $y_2$ con probabilità $p_2 = 1 - p_1$.

Quando $\lambda \ll \mu$, la probabilità $p_2$ diventa estremamente piccola mentre $y_2$ assume valori molto grandi: nel campionamento standard la seconda radice non viene quasi mai estratta, portando a una stima errata di media e deviazione standard. Applicando l'**Importance Sampling** alla scelta della radice (selezionando $y_1$ e $y_2$ con probabilità $0.5$ e ripesando opportunamente i campioni), si riesce a stimare correttamente entrambi i momenti anche per valori di $\lambda$ molto piccoli.

## Struttura della repository

- `tesi_Bartalucci.pdf`: testo completo della tesi.
- `Codice/`: implementazioni MATLAB degli esperimenti e dei confronti.
  - `IG_sampling_comparison.m`: confronto tra campionamento standard e Importance Sampling sulla Gaussiana Inversa.
  - `IG_sampling_comparison_vectorized.m`: versione vettorizzata del confronto.
  - `imp_sampl_from_very_imbalanced_mix_of_two_gaussians.m`: esempio introduttivo su un mixture fortemente sbilanciato di due gaussiane.
  - `Scaling/`: test su formulazioni con scaling dei parametri.
  - `Utility/`: script di supporto per grafici (PDF, CDF, integrale Monte Carlo).
  - `Altro/`: script di test e analisi aggiuntive (tra cui la ripartizione tra le due radici).
- `Latex/`: sorgenti LaTeX della tesi (`main.tex`, capitoli, tabelle, immagini e listati).


## Riferimenti principali

- Michael, J. R., Schucany, W. R., & Haas, R. W. (1976). *Generating Random Variates Using Transformations with Multiple Roots*. The American Statistician, 30(2), 88–90.
- Owen, A. B. (2013). *Monte Carlo theory, methods and examples*, Cap. 9. Stanford University.