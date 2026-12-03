La traccia del **CFD Homework #21** richiede lo studio fluidodinamico computazionale di un **orifizio (diaframma tarato) in un condotto circolare**, articolato in cinque obiettivi precisi:

1. **Correlazione numerica $C_d = f(Re)$:** determinare tramite una campagna di test CFD il coefficiente di efflusso $C_d$ in funzione del numero di Reynolds e ricavarne una legge analitica di fitting.
2. **Validazione con la letteratura:** confrontare la correlazione numerica ottenuta con formule consolidate da manuali o normative (es. ISO 5167, Miller, Idelchik, White/Munson).
3. **Analisi di indipendenza dalla griglia:** dimostrare tramite uno studio sistematico di convergenza su più mesh che i risultati non dipendono dalla discretizzazione spaziale.
4. **Visualizzazione dei campi:** produrre plot e scene chiare dei campi di **velocità** e **pressione** (evidenziando *vena contracta*, ricircoli e recupero parziale di pressione).
5. **Brief Memo (max 10 pagine PDF):** redigere una relazione tecnica sintetica che riassuma i risultati e **giustifichi criticamente le scelte di setup**, con focus specifico sul **modello di turbolenza**.

---

## 1. I 6 "Trucchi" e Semplificazioni Furbe (Prima di aprire STAR-CCM+)

In ottica sia di efficienza computazionale sia di discussione con i Teaching Assistants e all'esame orale con il Prof. Bonifetto, queste sei scelte progettuali riducono drasticamente i tempi di calcolo mantenendo il massimo rigore fisico:

1. **Dominio 2D Assialsimmetrico invece di 3D (risparmio del 95% del tempo):**
Il tubo è circolare e l'orifizio è concentrico. In regime stazionario RANS (media temporale), il flusso è **assialsimmetrico**. Modelando in STAR-CCM+ un dominio **2D Axisymmetric** (un rettangolo nel semipiano $y \ge 0$ con l'asse del tubo esattamente su $y = 0$), si passa da milioni di celle 3D a **40.000–80.000 celle 2D**. Ogni simulazione converge in pochi secondi e consente di spingere il raffinamento a parete fino a $y^+ < 1$ senza problemi di RAM. *(All'orale saprete giustificarlo richiamando la simmetria geometrica e l'assenza di effetti gravitazionali trasversali).*


2. **Geometria e Fisica 100% Parametriche (`Tools -> Parameters`):**
Non inserite numeri fissi nelle quote o nelle condizioni al contorno. Create subito i parametri globali `D_pipe`, `beta` ($\beta = d/D$), `t_orifice`, `rho`, `mu` e soprattutto **`Re_D`**. Impostando la velocità d'ingresso come espressione parametrica:



$$u_{\text{in}} = \frac{Re_D \cdot \mu}{\rho \cdot D}$$



per cambiare punto operativo vi basterà modificare il solo parametro `Re_D`.


3. **Orifizio a spigolo vivo (*Sharp-Edged Orifice*):**
Adottate uno spigolo vivo a $90^\circ$ sul lato di monte con piastra sottile ($t / D \approx 0.02 \div 0.04$). Dal punto di vista fisico, lo spigolo vivo **blocca il punto di separazione** dello strato limite in una posizione geometrica fissa: questo stabilizza la convergenza stazionaria ed elimina l'incertezza legata alla posizione del distacco, rendendo inoltre il vostro caso direttamente confrontabile con le correlazioni standard di letteratura (che assumono spigolo vivo).
4. **Lunghezze furbe a monte e a valle ($10\,D$ e $25\,D$):**
* **A monte ($L_{\text{up}} \ge 10\,D$):** permette al profilo di velocità (e turbolenza) di regolarizzarsi prima di avvertire il campo di pressione dell'orifizio.


* **A valle ($L_{\text{down}} \ge 20 \div 25\,D$):** a valle dell'orifizio si sviluppa una lunga bolla di ricircolo toroidale attorno al getto centrale (riattacco tipicamente a $4 \div 8\,D$). Se il `Pressure Outlet` è troppo vicino, la bolla tocca il contorno di uscita causando *reversed flow* e falsando la pressione. Con $25\,D$ a valle il flusso si riattacca e torna completamente sviluppato prima di uscire.




5. **Coerenza assoluta sulle "Prese di Pressione" per il calcolo di $C_d$:**
Il coefficiente di efflusso è definito dall'equazione di bilancio:

$$C_d = \frac{\dot{m} \sqrt{1 - \beta^4}}{A_0 \sqrt{2 \, \rho \, \Delta p}} = \frac{u_{\text{in}} \sqrt{1 - \beta^4}}{\beta^2 \sqrt{2 \, \Delta p / \rho}}, \qquad \text{con } A_0 = \frac{\pi d^2}{4}, \quad \Delta p = p_1 - p_2$$



In letteratura $C_d$ varia leggermente a seconda della posizione delle prese di pressione ($p_1, p_2$): **Corner Taps** (immediatamente a monte e a valle della piastra) oppure **$D$ e $D/2$ Taps** (a $1\,D$ a monte e $0.5\,D$ a valle, in corrispondenza della *vena contracta*). Scegliete una convenzione precisa, estraete $p_1$ e $p_2$ esattamente in quelle coordinate tramite `Point Probes` a parete e confrontatevi con la **correlazione di letteratura specifica per quella tipologia di prese**.
6. **Automazione dello Sweep su $Re$ con `Design Manager` e `Reuse Designs`:**
Invece di lanciare 10–12 simulazioni a mano, usate il **Design Manager** (o una `Simulation Operation` / macro Java). Attivando l'opzione *Reuse designs within search* (o inizializzando dal caso precedente), STAR-CCM+ usa il campo già convergente del $Re$ precedente come condizione iniziale del successivo, tagliando le iterazioni necessarie di oltre il 60%.



---

## 2. Road Map Dettagliata Passo-Passo

### Fase 1: Definizione del Caso Fisico e della Correlazione Benchmark

Prima di avviare STAR-CCM+, fissate su carta i parametri geometrici e il riferimento teorico:

* **Fluido:** Acqua liquida a proprietà costanti ($\rho = 997.56\text{ kg/m}^3$, $\mu = 8.887 \times 10^{-4}\text{ Pa}\cdot\text{s}$, valori di default in STAR-CCM+).


* **Geometria consigliata:** Diametro tubo $D = 0.05\text{ m}$ ($50\text{ mm}$), rapporto $\beta = d/D = 0.5$ ($\implies d = 0.025\text{ m}$), spessore piastra $t = 0.002\text{ m}$ ($2\text{ mm}$), tratto a monte $L_{\text{up}} = 0.5\text{ m}$ ($10\,D$), tratto a valle $L_{\text{down}} = 1.25\text{ m}$ ($25\,D$).
* **Range di Reynolds:** Selezionate **8–12 punti** spaziati in scala logaritmica, ad esempio $Re_D \in [10^3, \, 2 \times 10^5]$ (oppure concentratevi sul regime turbolento $Re_D \in [5 \times 10^3, \, 2 \times 10^5]$ se usate la normativa **ISO 5167-2 / Reader-Harris/Gallagher**, che è valida per $Re_D \ge 5000$ e $\beta \in [0.1, 0.75]$; per estendervi fino a $Re_D = 10^2 \div 10^3$ potete usare le formule di **Miller** o **Idelchik**).
* **Valore asintotico atteso:** Per $\beta = 0.5$ e spigolo vivo ad alti $Re$, $C_d$ tende asintoticamente a **$C_{d,\infty} \approx 0.602 \div 0.606$**, mentre cresce leggermente scendendo verso bassi $Re$ (fino a $\approx 0.63 \div 0.65$ intorno a $Re_D \sim 10^3$, per poi calare in regime puramente laminare $Re_D < 100$).

---

### Fase 2: Geometria e Mesh Strategica in STAR-CCM+ (v. 2502.0001)

1. **Creazione 3D-CAD 2D:**
* Disegnate nel piano $XY$ il profilo longitudinale del mezzo tubo ($0 \le y \le D/2$) sottraendo il rettangolo della piastra dell'orifizio (tra $y = d/2$ e $y = D/2$, di spessore $t$).


* Verificate che il bordo inferiore coincida esattamente con $y = 0$.


* Fate clic destro sul Body $\rightarrow$ **Badge for 2D Meshing**, assegnate le superfici (`Inlet`, `Outlet`, `Axis`, `Wall_Pipe`, `Wall_Orifice`) a una `Region` ed eseguite **Convert to 2D**.




2. **Strategia di Meshing (`Automated Mesh (2D)`):**
* **Mesher:** `Polygonal Mesher` (o `Quadrilateral Mesher`) + `Prism Layer Mesher`.


* **Volumetric Control (Refinement Box):** Create un blocco di raffinamento attorno alla piastra dell'orifizio (da $-2\,D$ a $+8\,D$ assialmente e su tutta l'altezza radiale $0 \le y \le D/2$) con dimensione cella ridotta a circa $1/4$ del `Base Size`. Questo cattura senza diffusione numerica la separazione allo spigolo, la *vena contracta* (che si forma a circa $0.5\,D$ a valle) e lo strato di taglio (*shear layer*) del getto.


* **Dimensionamento del Prism Layer (Punto critico!):** Nella gola dell'orifizio la velocità media sale di un fattore $1/\beta^2 = 4$ (per $\beta=0.5$). Dimensionate lo spessore del primo strato $\Delta y_1$ usando la velocità di gola $u_0 = u_{\text{in}}/\beta^2$ al massimo $Re_D$ simulato, in modo da ottenere **$y^+ \approx 1$** anche sulla parete interna del foro (tipicamente $\Delta y_1 \approx 2 \div 5\ \mu\text{m}$, con **15–20 prism layers** e *stretching ratio* $1.15 \div 1.20$).





---

### Fase 3: Scelta dei Modelli Fisici e Giustificazione della Turbolenza

Poiché la traccia chiede esplicitamente di motivare il setup con particolare riferimento al modello di turbolenza, impostate il `Physics Continuum` così e preparate queste motivazioni per il memo:

| Nodo del `Physics Continuum` | Impostazione consigliata | Razionale fisico-numerico (da inserire nel Memo) |
| --- | --- | --- |
| **Space** | `Axisymmetric` | Riduce il costo computazionale sfruttando la simmetria cilindrica del dominio e del flusso medio RANS.

 |
| **Time** | `Steady` | Ricerca dello stato asintotico medio temporale ($\partial/\partial t = 0$).

 |
| **Flow & EoS** | `Segregated Flow` + `Constant Density` | Flusso incomprimibile a basso numero di Mach ($\nabla \cdot \mathbf{u} = 0$), risolto tramite accoppiamento pressione-velocità SIMPLE.

 |
| **Turbulence Model** | **`k-omega SST` (Menter)** | **Scelta chiave:** combina la formulazione $k\text{-}\omega$ nello strato limite (accurata in presenza di **forti gradienti di pressione avversi, separazione netta e bolle di ricircolo**) con la formulazione $k\text{-}\varepsilon$ nel getto libero (*freestream*), evitando i limiti dello Standard $k\text{-}\varepsilon$ che sovrastima la viscosità turbolenta $\mu_t$ nelle zone di ristagno e separazione.

 |
| **Wall Treatment** | **`All-y+ Wall Treatment`** (con mesh a $y^+ \approx 1$) | Garantisce l'integrazione diretta fino al *viscous sublayer* ($u^+ = y^+$) sia nelle zone ad alta velocità (gola dell'orifizio, $y^+ \approx 1$) sia nelle zone di ristagno/riattacco della bolla di ricircolo dove $\tau_w \to 0 \implies y^+ \to 0$, evitando le ipotesi di equilibrio locale delle *wall functions* classiche che falliscono nella separazione.

 |
| **Discretization** | **2nd-Order Upwind** (Momentum & Turbulence) | Elimina la falsa diffusione numerica del 1° ordine che altrimenti smorzerebbe il getto centrale e altererebbe il recupero di pressione a valle.

 |

* **Condizioni al Contorno:**
* `Inlet`: `Velocity Inlet` con $u = u_{\text{in}}(Re_D)$, intensità turbolenta $I \approx 5\%$ e rapporto di viscosità turbolenta $\mu_t/\mu \approx 10$.
* `Outlet`: `Pressure Outlet` con pressione relativa statica $p_{\text{rel}} = 0\text{ Pa}$.


* `Axis`: `Axis` sul bordo inferiore ($y=0$).


* `Wall_Pipe` e `Wall_Orifice`: `Wall` con condizione di aderenza (*No-Slip*).





---

### Fase 4: Grid Independence Analysis (Linee Guida ERCOFTAC / AIAA)

Eseguite questo studio **prima** di lanciare l'intero sweep su $Re$, fissando un numero di Reynolds elevato (es. $Re_D = 5 \times 10^4$, il più severo per i gradienti):

1. Create **4 livelli di griglia** scalando sistematicamente il `Base Size` con un rapporto costante $r \approx 1.4 \div 1.5$ (es. **Coarse** ~15k celle, **Medium** ~35k celle, **Fine** ~75k celle, **Very Fine** ~150k celle), mantenendo invariato lo spessore del primo prism layer affinché $y^+ < 1$ in tutti i casi.


2. Monitorate due quantità di controllo:
* **Variabile integrale principale:** il salto di pressione $\Delta p$ (o direttamente $C_d$).
* **Variabile locale di controllo:** la velocità assiale massima $u_{\max}$ nella *vena contracta* (sensibile alla diffusione numerica nel getto).




3. Costruite una tabella riportando numero di celle $N$, $C_d$, $u_{\max}$, scostamento percentuale rispetto alla griglia precedente ($e_{\text{rel}} < 1\%$) e, per un rigore da lode, il **Grid Convergence Index ($\text{GCI}$)** tra Medium e Fine. Selezionate la griglia **Fine** per la campagna parametrico-numerica.



---

### Fase 5: Sweep su $Re$, Fitting della Correlazione e Post-Processing

1. **Monitoraggio della convergenza per ogni $Re$:**
* Non fermatevi solo ai residui (che devono scendere di almeno 4–5 ordini di grandezza): create un `Monitor` su $\Delta p$ e uno sul bilancio di portata $\dot{m}_{\text{in}} - \dot{m}_{\text{out}}$ per verificare che raggiungano un plateau perfettamente piatto.


* Controllate una scena scalare di `Wall Y+` al massimo $Re_D$ per dimostrare nel memo che $y^+ \le 1\text{–}2$ su tutte le pareti.




2. **Estrazione e Fitting in Python/MATLAB:**
* Calcolate $C_d$ per ogni punto simulato ed eseguite una regressione non lineare su una forma funzionale fisicamente coerente con la teoria dello strato limite (es. modello tipo Reader-Harris / Miller):

$$C_d(Re_D) = C_{d,\infty} + \frac{a}{Re_D^b}$$



(tipicamente con $b = 0.5$ o $b = 0.75$ fissato o lasciato libero al fit).
* Plottate sullo stesso grafico: **punti CFD**, **correlazione fittata** (con $R^2$ ed errore RMS) e **correlazione di letteratura** (con banda di tolleranza $\pm 1\% \div 2\%$).


3. **Scene e Plot obbligatori da inserire nel Memo:**
* **Campo di Velocità (`Scalar Scene` + `Vector Scene` / Streamlines):** zoom sulla zona dell'orifizio ($-1\,D \le x \le +6\,D$) che mostri chiaramente: (a) il piccolo vortice di ristagno nell'angolo a monte, (b) l'accelerazione e la **contrazione della vena fluida (*vena contracta*)** subito a valle della gola, e (c) l'ampia bolla di ricircolo esterna fino al punto di riattacco.
* **Campo di Pressione (`Scalar Scene` + `XY Plot` assiale):** mappa 2D della pressione statica accompagnata dal profilo 1D $p(x)$ lungo l'asse e lungo la parete, evidenziando la leggera sovrappressione a monte, il crollo brusco fino al minimo nella *vena contracta*, il recupero parziale a valle e la perdita di carico irreversibile permanente $\Delta p_{\text{perm}}$.



---

### Fase 6: Struttura Consigliata per il Brief Memo (Max 10 Pagine)

Per massimizzare il punteggio rispettando rigorosamente il limite delle 10 pagine, suddividete il PDF in questo modo:

1. **Obiettivo e Formulazione Teorica (1.5 pagine):** definizione del problema, bilancio di massa/Bernoulli, definizione di $C_d$ e posizione delle prese di pressione, presentazione della correlazione di letteratura scelta come benchmark.
2. **Setup Numerico e Razionale dei Modelli (2.5 pagine):** giustificazione del dominio 2D assialsimmetrico, strategia di mesh (Volumetric Control + Prism Layer), analisi critica della scelta del modello di turbolenza **$k\text{-}\omega$ SST** rispetto a $k\text{-}\varepsilon$ e verifica del trattamento a parete $y^+$.


3. **Analisi di Indipendenza dalla Griglia (1.5 pagine):** tabella comparativa delle 4 mesh, grafico asintotico di $C_d$ e $u_{\max}$, calcolo dell'errore relativo / GCI e criteri di convergenza adottati.


4. **Campi Fluidodinamici: Velocità e Pressione (2 pagine):** scene 2D e profili 1D commentati fisicamente (*vena contracta*, ricircoli, recupero di pressione).
5. **Correlazione $C_d(Re)$ e Confronto con la Letteratura (2 pagine):** tabella riassuntiva dei run, grafico comparativo $C_d$ vs $Re_D$ (CFD + fit + letteratura), equazione esplicita della correlazione ricavata e discussione critica degli scostamenti.
6. **Conclusioni (0.5 pagine):** sintesi sintetica dei risultati raggiunti.

---