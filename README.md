# Drift Readout Simulation

Simulazione del drift e del segnale indotto con Garfield++ e ROOT.

## Requisiti

- CMake
- Garfield++
- ROOT con `ROOTDataFrame`
- PyROOT
- NumPy
- `nlohmann_json` (versione 3.2 o successiva)

## Esecuzione

Da Linux o WSL, con Garfield++ e ROOT configurati:

```sh
bash setup.sh
bash run.sh 01 generategas
bash run.sh 01 mergegas
bash run.sh 01 simulation
bash run.sh 01 reprocess 02
bash run.sh 01 analysis
bash run.sh 01 waveform --event 0
bash run.sh 01 raw-signal --event 0
```

`setup.sh` crea le directory necessarie; `run.sh` lo richiama automaticamente. Il numero del run è obbligatorio e viene usato nei nomi `results/runXX.*`. Se si rilancia un numero già presente, i file corrispondenti vengono spostati in una sottocartella datata di `results/backup` prima della simulazione. La modalità `generategas` configura CMake, compila il target `generateGas` e lo esegue per produrre i file `.gas` richiesti. La modalità `mergegas` configura CMake, compila il target `mergeGas` e unisce i due file sorgente nella directory `./gas_files`, oppure in una directory passata come argomento. La modalità `simulation` configura CMake, compila `drift` e lo avvia. Per passare JSON personalizzati: `bash run.sh 01 simulation config/config.json config/simulation.json`.

La modalità `reprocess` ricompila ed esegue `reprocess.C` specificando il run sorgente e il nuovo numero da assegnare ai file prodotti. Usa `config/config.json` oppure un file di configurazione passato come argomento:

```sh
bash run.sh 01 reprocess 02
bash run.sh 01 reprocess 02 config/config.json
```

Il reprocessing richiede `results/runXX.root`, `results/runXX_waveform.root` e `results/runXX_configurations.txt` del run sorgente. Usa il branch `waveform` già salvato, quindi non rimodella i segnali e non applica i nuovi valori di `shaper`, `shaping_time_ns` o `gain_mV/fC`. Ricalcola `q_peak`, `t_peak`, `t_rise` e `t_fall` con la stessa scansione campione-per-campione di `drift.C`, aggiornando saturazione e soglie dai parametri correnti. Shaper e guadagno originali sono letti dalla configurazione sorgente per convertire correttamente soglie e saturazione. Crea `results/runYY.root` e `results/runYY_configurations.txt`, lasciando invariati i file del run sorgente; il numero di destinazione deve essere diverso e i file di destinazione non devono già esistere.

Ogni simulazione salva in `results/runXX_configurations.txt` il contenuto dei due JSON effettivamente utilizzati (`config.json` e `simulation.json`), con intestazioni che li distinguono.

Oltre a `results/runXX.root`, per impostazione predefinita la simulazione scrive `results/runXX_waveform.root` e `results/runXX_raw_signal.root`. Il TTree `results` contiene il numero progressivo `event`, da 1 a N. Il TTree `waveforms` contiene una entry per evento, con lo stesso numero `event`, il vettore `float` `waveform` dopo lo shaper e il vettore `float` `raw_signal` prima dello shaper. Il TTree `raw_signals` nel file raw contiene una entry per evento, con lo stesso numero `event` e il vettore `float` di campioni `raw_signal`. I file dei segnali sono scritti in modo incrementale, compresso e suddiviso in cluster da circa 30 MB. Si leggono con `ROOT::RDataFrame("waveforms", "results/runXX_waveform.root")` e `ROOT::RDataFrame("raw_signals", "results/runXX_raw_signal.root")`.

Nel TTree `results` di `results/runXX.root`, ogni evento include `totalCharge` come integrale del valore assoluto della corrente campionata, `nPrimaries` (numero di cluster primari) e i vettori `clusterX`, `clusterY`, `clusterZ`, `clusterT`, `clusterE` e `clusterElectrons`. Ogni elemento corrisponde allo stesso cluster nell'ordine restituito da Garfield++; `clusterElectrons` contiene il numero di elettroni del cluster.

Quando sono attivi i grafici dei segnali, il primo pannello di ogni evento mostra anche un cerchio nella posizione x-y di ciascun cluster; il raggio è proporzionale al numero di elettroni rispetto al cluster più popolato dell'evento.

La modalità `analysis` legge il ROOT del run e crea `results/runXX_histograms.root` e `results/runXX_histograms.png`.
Gli istogrammi includono anche la distanza 3D e la differenza temporale assoluta tra cluster consecutivi, il numero di elettroni per cluster e l'energia per cluster.
L'istogramma della distanza 3D viene fittato con `N(x) = n exp(-n x)` (asse in cm); il parametro `n` è il numero di coppie elettrone/ione per cm.
La canvas include inoltre `h_clusters_per_event`, con la distribuzione del numero di cluster primari per singolo evento.
La stessa analisi crea inoltre `results/runXX_correlations.root` e `results/runXX_correlations.png`, con i grafici di correlazione tra carica totale, ampiezza di picco, rapporto tra ampiezza di picco e carica totale, ToT, tempo di salita e posizione y della traccia. Include il guadagno in funzione di `trackY`, calcolato come `totalCharge / (N_primary × e)` con `e = 1.602176634 × 10⁻⁴ fC`, e il rapporto tra il massimo numero di elettroni in un cluster e il totale degli elettroni primari in funzione del totale degli elettroni primari. Gli eventi senza elettroni primari sono esclusi da entrambi i grafici.

La macro `utils/spatial_res.cpp` divide la correlazione del tempo-at-threshold con la posizione y in 23 sezioni, proietta la distribuzione del tempo in ciascuna e la fitta con una Crystal Ball. Interpola gli MPV dei fit riusciti con una spline cubica limitata a `trackY` tra -0,65 e 0 cm, sovrapposta ai punti MPV e alla correlazione originale. Salva inoltre in `results/runXX_time_res.png` la sigma temporale di ogni fit Crystal Ball e l'RMS di ogni distribuzione in funzione del centro della slice; il grafico e i dati sono anche nel file `results/runXX_spatial_res.root`. Il grafico `results/runXX_drift_velocity.png` confronta la velocità dalla derivata della spline e dal fit lineare con le tre curve Garfield (Ar-CO₂ 90-10, 85-15 e 70-30). Per queste ultime servono `results/gasParameters.root` con il canvas `cm` e il file del campo elettrico del run, con il canvas `cf1`; la macro estrae da quest'ultimo il campo lungo x=0 e interpola le curve Garfield nel range di y da -0,7 a 0 cm. La macro usa inoltre la spline per ricostruire la posizione y di ogni evento del TTree `results` a partire dal tempo-at-threshold, calcola il residuo (y ricostruita meno y vera) e mostra le distribuzioni dei residui, ciascuna fittata con una Crystal Ball, in sette intervalli di `y` vera. Il grafico delle distribuzioni è salvato in `results/runXX_spatial_residuals.png`; il grafico di `sigma` dei fit e dell'RMS dei residui in funzione del centro della slice è salvato in `results/runXX_spatial_residual_widths.png`, con larghezze in µm e asse verticale da 0 a 600 µm. Su `sigma` dei residui del fit lineare viene anche eseguito un fit della somma in quadratura `sqrt((n exp(-n |x|))^2 + d|x| + (c + f exp(kx))^2)`, con `x` pari alla y vera e parametri `n > 10`, `d > 0`, `c > 0`, `f > 0`, `k >= 1`. I valori iniziali sono `n = 40`, `c = 70`, `f = 100`, `k = 20`; `d` è inizializzato in base alla larghezza massima misurata. Le componenti di ionizzazione primaria e diffusione dipendono da `|x|`; il contributo elettronico è `c + f exp(kx)`. La curva complessiva e le tre componenti sono visibili nel PNG e nella canvas ROOT `c_resolution_components_fit`; le funzioni e i parametri fittati, con le incertezze, sono salvati nel ROOT file e stampati in console. Per esempio:

```sh
root -l -q 'utils/spatial_res.cpp("20")'
```
Nel grafico delle larghezze sono mostrate anche separatamente le tre componenti del fit (ionizzazione primaria, diffusione ed elettronica) e i valori fittati di `n`, `d`, `c` con le relative incertezze; gli stessi valori sono stampati in console.
Il parametro MPV delle Crystal Ball dei residui spline e lineari è salvato, con le incertezze, nel ROOT file e nella canvas `c_residual_mpv`, in funzione del centro della slice di true track y; i valori sono espressi in µm.
Il fit della risoluzione spaziale e le tre componenti sono salvati anche nella canvas ROOT `c_resolution_components_fit`, insieme ai punti del fit lineare.

La macro `utils/analyseGas.C` carica direttamente da Garfield++ le tabelle `gas_files/ar_co2_90_10.gas`, `gas_files/ar_co2_85_15.gas` e `gas_files/ar_co2_70_30.gas`. Con l'ambiente Garfield++ configurato, interroga il medium su un intervallo logaritmico di campo elettrico da 1 a 10⁶ V/cm e confronta nello stesso grafico velocità di drift e coefficienti di diffusione longitudinale e trasversale per le tre miscele. Salva i canvas nel file `results/gasComparison.root` e le immagini in formato PNG; non richiede `results/gasParameters.root`:

```sh
root -l -q 'utils/analyseGas.C()'
```

La modalità `waveform` esegue `analyse_waveform.py` con `python3` sul file `results/runXX_waveform.root`. Per visualizzare un evento specifico:

```sh
bash run.sh 01 waveform --event 0
bash run.sh 01 waveform --overlay
```

La macro `utils/DT_investigations.C` cerca nel run le waveform degli eventi che soddisfano gli intervalli inclusivi di `t_rise` e `trackY` (`y1` nel TTree `results`). Abbina gli eventi tramite il branch `event` e salva in `results/runXX_selectedWF_<spazio assoluto min>-<max>_<t_rise min>-<max>.pdf` al massimo 40 eventi dettagliati. Per esempio, un intervallo spaziale `-0.6`–`-0.5` e temporale `0`–`90` produce `runXX_selectedWF_0.5-0.6_0-90.pdf`; se l'intervallo spaziale attraversa zero, il limite assoluto inferiore è `0`. Per ogni evento aggiunge una pagina con le waveform dopo lo shaper e il `raw_signal`, e una con la proiezione XY della traccia, il punto iniziale `(x1, y1, z1)`, la carica totale e i cluster rappresentati da cerchi con area proporzionale al numero di elettroni. In fondo al PDF aggiunge un istogramma del rapporto tra il massimo numero di elettroni in un cluster e il totale degli elettroni primari, con una entry per ciascun evento selezionato (inclusi quelli oltre i 40 eventi dettagliati):

```sh
root -l -q 'utils/DT_investigations.C("01", 100.0, 500.0, -0.65, 0.0)'
```

Senza opzioni lo script salva il grafico dell'evento 0; `--event` seleziona un altro indice da zero. Con `--overlay` seleziona tutte le waveform con un solo massimo locale di ampiezza almeno il 10% del massimo assoluto, allinea il picco a `t = 0` e normalizza l'ampiezza assoluta a 1, quindi salva tutte le curve sovrapposte in un PDF. `--output percorso.pdf` permette di scegliere il nome del file in entrambe le modalità; le opzioni si possono passare attraverso `run.sh`.

La modalità `raw-signal` esegue `analyse_raw_signal.py` sul file `results/runXX_raw_signal.root` e salva il grafico della corrente raw dell'evento 0 in PDF. `--event` seleziona un evento diverso e `--output percorso.pdf` permette di scegliere il file di output. Con `--fourier` calcola lo spettro di ampiezza monolatero di ogni evento, li somma e salva un unico grafico in `results/runXX_raw_signal_fourier_spectrum.pdf`:

```sh
bash run.sh 01 raw-signal --fourier
```

La frequenza è espressa in GHz (campionamento a 1 ns); l'ampiezza rappresentata è la somma degli spettri dei singoli eventi.
Con `--reconstruct --frequency-range MIN_GHZ MAX_GHZ` ricostruisce i primi 10 segnali usando solo i bin di frequenza nell'intervallo inclusivo e salva in `results/runXX_raw_signal_reconstructed_MIN-MAXGHz.root` (con i limiti sostituiti dai valori selezionati) un TTree `reconstructed_signals` con i branch `event`, `original_raw_signal` e `reconstructed_raw_signal`, oltre a una canvas `reconstruction_entry_00`–`reconstruction_entry_09` per ciascun evento processato, con i due segnali sovrapposti. L'opzione `--output` consente di specificare un altro file ROOT:

```sh
bash run.sh 01 raw-signal --reconstruct --frequency-range 0.1 0.5
```

## Configurazione

`config/config.json` contiene particella (`particle`) ed energia in eV (`energy_eV`), oltre a shaper, gain, saturazione ASIC, tensioni, geometria e percentuali del gas. Particella ed energia sono condivise dai percorsi di simulazione che usano `TrackHeed`; l'energia deve essere positiva. `asic_saturation_mV` imposta la saturazione ASIC (600 mV di default): limita il modulo del picco salvato come `q_peak` a `asic_saturation_mV / gain`, mantenendone il segno; non modifica i campioni della waveform. `config/simulation.json` controlla le modalità di simulazione; `signalInduction` include numero di eventi, limiti `y_min`/`y_max`, opzioni di stampa e grafici e i booleani `save_waveforms` e `save_raw_signals` per abilitare o disabilitare separatamente la scrittura dei rispettivi file ROOT. La flag `deltaRay` è `true` per default; impostandola a `false` viene disabilitato il trasporto degli elettroni delta (`DisableDeltaElectronTransport`). I limiti sono frazioni tra 0 e 1 della semilarghezza della cella; valori uguali fissano una posizione costante.

Il parametro `shaper` accetta `0` (VTX), `1` o `3`. Lo shaper VTX usa `transferVTX`: per `t > t0` calcola `gain * ((t - t0) / (n * tau))^n * exp(n - (t - t0) / tau)`, altrimenti restituisce zero. I parametri sono `gain = -39.6/40 mV/fC`, `n = 3.34`, `tau = 3.06 ns` e `t0 = 1.463 ns`. L'uscita è in mV: imposta `thr_rise` e `thr_fall` in mV. `shaping_time_ns` si applica solo agli shaper 1 e 3, le cui soglie restano in fC.

La macro ROOT `utils/plot_transfer_functions.C` sovrappone le risposte VTX e degli shaper di primo e terzo ordine, normalizzate al rispettivo picco per confrontarne la forma. Il tempo di shaping predefinito è 25 ns; per modificarlo e generare `plot/transfer_functions.png`:

```sh
root -l -q 'utils/plot_transfer_functions.C(50.0)'
```

La macro `utils/simulate_shaper3_square_pulse.C` simula 10.000 eventi, ciascuno con un treno di 400 impulsi quadri da 0,4 µA e 1 ns. Per ogni evento, il ritardo `delayNs` è uniforme tra 0 e 100 ns e i tempi di arrivo dei singoli impulsi sono uniformi tra `delayNs` e `delayNs + TimeSpreadNs`. Convolge il treno con lo shaper di terzo ordine (tempo di shaping predefinito 25 ns e guadagno 2 mV/fC), misura il primo attraversamento della soglia di 1 mV e lo rappresenta in funzione della posizione `delayNs × 50 µm/ns`. `TimeSpreadNs` è il terzo argomento della macro e vale 100 ns per default. Salva il grafico PNG e un file ROOT con nomi `plot/DTrelation_tauXX_spreadYY` (dove `XX` e `YY` sono tempo di shaping e TimeSpread in ns, con `p` per eventuali decimali); il ROOT contiene il grafico, la waveform del primo evento e i dati dei 10.000 eventi:

```sh
root -l -q 'utils/simulate_shaper3_square_pulse.C()'
root -l -q 'utils/simulate_shaper3_square_pulse.C(25.0, 2.0, 50.0)'
```

I percorsi dei file `.gas` e delle mobilità ioniche in `drift.C` devono essere disponibili e, se necessario, adattati all'ambiente locale.

La modalità `generategas` produce i file `.gas` nella directory `./gas_files`. La modalità `mergegas` configura CMake, compila il target `mergeGas` ed esegue il merge dei due file sorgente:

```sh
bash run.sh 01 mergegas
bash run.sh 01 mergegas /percorso/alla/directory/gas
```

Il primo comando usa `./gas_files`; il secondo usa una directory personalizzata. CMake può compilare direttamente il target con:

```sh
cmake -S . -B build
cmake --build build --target mergeGas
./build/mergeGas ./gas_files
```

In alternativa, è possibile utilizzare la macro ROOT direttamente:

```sh
root -l -q mergeGas.C
```

La directory deve esistere e contenere entrambi i file sorgente. `mergeGas.C` stampa un errore su `stderr` e termina con codice `1` se la directory o uno dei file sorgente manca; non esegue il merge in questi casi.