---
orphan: true
---

# Audit GPU di PyORBIT 12 — 2 dicembre 2026

Questo documento conserva il rapporto relativo a una patch preparata sul commit
`a5685f1`. Per i comandi applicabili al checkout attuale, i risultati verificati
e la riproduzione storica, consulta la [guida GPU](gpu_usage.md). Il solver di
Keplero è stato aggiornato dopo la base esaminata. I dati e le configurazioni
dell'esempio dynesty di Kepler-63 b sono presenti nel commit della PR #96.

Base verificata: `main`, commit `a5685f102415b96d54c453d2b77c88e7714fbd7d`
(«Docs update», 2 dicembre 2026, 10:46:17 UTC).
Patch: `pyorbit12_gpu_consistency.patch`.

La patch aggiorna documentazione e messaggi diagnostici e aggiunge uno strumento
riproducibile con relativi controlli locali. Non cambia dipendenze, allowlist,
algoritmi scientifici o implementazioni dei sampler. Nessuna modifica remota,
nessun push e nessuna PR sono stati eseguiti.

## Esito della verifica

Le incongruenze segnalate sono confermate. Sono emersi anche limiti di esecuzione
che la vecchia guida nascondeva con affermazioni troppo generali.

| Area | Riscontro nel codice | Correzione / conseguenza |
|---|---|---|
| Stack | Python `>=3.14`; NumPy `==2.5.5`; SciPy `==1.18.1`; JAX/jaxlib `==0.12.1`; extra con `jax[cuda12]==0.12.1`, `ml-dtypes==0.7.0`, `cupy-cuda12x>=14.2.0,<15`, `jaxoplanet==0.2.0` | La guida distingue esplicitamente questi requisiti dallo stack storico. Nessun downgrade suggerito. |
| Dipendenze di base | S+LEAF `>=2.1.20`, tinygp `>=0.3.1`, emcee `>=3.1.6`, dynesty `>=3.1.0` sono dipendenze base | Rimossi i vecchi pin attribuiti all'extra. Le versioni risolte vanno registrate. |
| Dipendenze sorgente | `extra_requirements.txt` installa i fork Git di PyDE e batman; non è il vecchio lockfile CPU | Aggiunto il comando separato di installazione; batman serve anche durante l'inizializzazione GPU del transito. |
| Diagnostica | `gpu_backend.initialize()` consigliava JAX 0.6.2 e attribuiva il problema quasi automaticamente a jaxlib CPU | Ora indica `pyproject.toml` e `python -m pip install -e '.[gpu]'`, conserva l'errore originale e invita a verificare driver, visibilità, VRAM e variabili di piattaforma. Nessun nuovo pin duplicato nel messaggio. |
| Redirect | Il fallback per varianti Batman sconosciute suggeriva `pytransit_transit`, che il gate rifiuta | Suggerisce il solo transito circolare/quadratico supportato, oppure `gpu: false`. |
| Allowlist | 25 classi modello ammesse; non significa che tutte le operazioni siano sulla GPU | Tabella con classi, keyword YAML esatte, alias e percorso effettivo. Corretti `common_offset` / `common_jitter` e i nomi dei GP. |
| Transit timing | `TransitTimeKeplerian` usa `np.floor`; il ramo con Tc esplicito non usa neppure la conversione JAX | Descritto come percorso misto/host, non come solver interamente GPU. |
| Fotometria | `Batman_Transit` richiede proprio `orbit: circular` e LD quadratica; `e=0` fissato su `orbit: keplerian` non basta | Vincolo esplicitato, insieme alle unità dell'esposizione. TTV, PyTransit, fotodinamica e varianti restano esclusi. |
| Common | `GPU_ALLOWED_COMMON` non comprende ogni common: mancano per esempio `CommonSpectrograph` e `CommonExomoons` | Rimossa l'affermazione «tutti i common sono sempre ammessi». |
| CPU baseline | `gpu: false` disattiva il dispatch PyORBIT ma non forza JAX sulla CPU | CPU e CUDA vengono selezionate prima dell'import, in processi separati. |
| Device | Si usa la prima GPU visibile; il mask preesistente prevale su `gpu_device`, che ha default 0 | Esplicitata la differenza tra maschera CUDA e indice runtime. |
| VRAM | Default generali 0.30/preallocazione o 0.10/on-demand; euristica sulla prima riga di nvidia-smi; variabili esistenti preservate | Rimossa la promessa di un tetto VRAM rigido e del budget universale da 29 GiB; CuPy e contesti CUDA consumano memoria separatamente. |
| emcee | GPU senza pool anche nel warmup PyDE; F-batch solo con GPU, prior incluse, emcee major 3 e struttura batchable | Documentati esclusione di GP/transiti/trend dal batching, fallback runtime e semantica dei blob non finiti. Non esiste un'opzione YAML GPU `vectorize`. |
| dynesty | `gpu_workers > 1` seleziona il pool anche con `gpu: false`; `_build_mc()` nei worker non inizializza il backend PyORBIT | Limite documentato; ricetta attuale con `gpu_workers: 1`. Correggere il runtime richiede un intervento separato e un test CUDA nei worker. |
| Start method dynesty | La sorgente ufficiale di dynesty 3.1.0 usa esplicitamente `get_context('spawn')` | Verificato dalla dipendenza, non dedotto dai commenti PyORBIT; versioni successive consentite dal lower bound vanno registrate. |
| Altri sampler | `dynesty_static` è un file separato senza guard GPU; standalone PyDE, MPI, Nautilus e gli altri sampler non ereditano le protezioni emcee | Tabella/descrizione delle differenze, con indicazione esplicita del pool CPU da disattivare nel sampler statico. |
| Results | La CLI `pyorbit_results` non chiama `gpu_backend.initialize()`; lo stato `_enabled` non viene ripristinato dalla YAML | Distinta l'esecuzione results dal fit. Documentati spawn/preflight/timeout/teardown/fallback già presenti, senza presentare il vecchio hang come bug ancora privo di fix. |
| Script assenti | L'albero del commit esaminato non contiene `development/` | Nuovo probe portabile incluso nella patch; vecchi strumenti rinviati al worktree storico. |
| Richiami laterali | Tre pagine GP dicevano «instruction incoming»; la home generalizzava l'accelerazione | Collegate alla guida corretta e alle restrizioni effettive. |

Il mancato `initialize()` nei worker dynesty è un riscontro sul codice:
in un interprete avviato con spawn `_enabled` riparte da `False`;
`PYORBIT_GPU=1` configura l'ambiente JAX ma non modifica tale variabile.
Non è stato eseguito un fit CUDA multiprocesso per quantificarne l'effetto.

## Benchmark: cosa è storico e cosa è verificato

| Evidenza | Stack / natura | Stato di questo audit |
|---|---|---|
| PR #96, campagna beta; clean run datato 18 novembre 2026 nella vecchia guida | JAX 0.6.2, jaxoplanet 0.1.0, CuPy 13.x, NumPy <2 | Letta e attribuita come storica; non rieseguita. |
| Parità transito `7.794e-9`, ESP `1.742e-7`, tinygp `1.935e-9` | Risultati riportati dagli strumenti storici | Non costituiscono certificazione di JAX 0.12.1/jaxoplanet 0.2.0/CuPy 14. |
| Kepler N=100000: 36.55×; ESP: 0.18× | Timing di singole superfici | Non sono speedup del fit completo. |
| F-batch ~1.83–1.87× | Harness A/B separato, ereditato dal record storico | Non attribuito al clean fit GP. |
| Kepler-63b: CPU 25.9 s, GPU 69.8 s | 68 walker, 500 step, GP che disabilita F-batch | Risultato storico favorevole alla CPU di ~2.7×; la purezza della baseline CPU non si deduce dal solo flag. |
| Nuovo stack dichiarato in main | Analisi sorgenti e controlli locali | Nessun nuovo tempo CUDA e nessuna nuova certificazione numerica. |

L'ambiente disponibile per questo lavoro ha Python 3.12.16, NumPy 2.3.5 e
SciPy 1.17.0; non ha JAX, jaxoplanet, CuPy, tinygp, emcee, S+LEAF, batman,
Python 3.14 o `nvidia-smi`. Non è stata aggirata la richiesta Python `>=3.14`.
Il probe rifiuta questo ambiente con exit code 1 e `pass: false`.
La disponibilità e la risoluzione dei pacchetti richiesti vanno verificate nella
macchina WSL di destinazione; leggere il manifest non equivale a installarlo.

## Applicare la patch in WSL

Scaricare la patch; adattare i due percorsi seguenti. La repository remota non
viene modificata da nessuno di questi comandi.

```bash
cd "$HOME/repos/PyORBIT"
PATCH=/mnt/c/Users/NOME_UTENTE/Downloads/pyorbit12_gpu_consistency.patch
sha256sum "$PATCH"
# SHA256 atteso:
# 9ab8ab31bca3d1b06da1471e3a5f813c0ce98fba39dc5c23257ffaf18d952d5e

git status --short
git apply --check "$PATCH"
git apply "$PATCH"
git diff --check
git diff --stat
```

La patch è verificata sulla base indicata. Se la copia WSL ha modifiche locali
o main è avanzato, `--check` deve precedere l'applicazione. Per una verifica
isolata sulla stessa base, dalla repository originale:

```bash
git fetch origin main
git worktree add --detach ../PyORBIT-gpu-audit a5685f102415b96d54c453d2b77c88e7714fbd7d
cd ../PyORBIT-gpu-audit
git apply --check "$PATCH"
git apply "$PATCH"
```

`git fetch` legge il remoto; non esegue push. Per annullare la sola patch prima
di altri interventi sui medesimi file:

```bash
git apply --reverse --check "$PATCH"
git apply --reverse "$PATCH"
```

## Riprodurre le verifiche sullo stack attuale

La guida inclusa contiene le istruzioni complete di installazione e i comandi
per la riproduzione storica. Per il nuovo probe, in WSL con driver NVIDIA
funzionante e Python 3.14:

```bash
python3.14 -m venv .venv-gpu
source .venv-gpu/bin/activate
python -m pip install --upgrade pip
python -m pip install -e '.[gpu]'
python -m pip install -r extra_requirements.txt
python -m pip check
python -m pip freeze --all > gpu-environment.txt
nvidia-smi

python -m unittest discover -s tests -p test_gpu_documentation.py -v
python development/gpu_cpu_parity.py --backend cpu --out gpu-audit/cpu --repeats 11
python development/gpu_cpu_parity.py --backend cuda --out gpu-audit/cuda --repeats 11
python development/gpu_cpu_parity.py --compare gpu-audit/cpu gpu-audit/cuda \
  --out gpu-audit/comparison
```

Usare directory nuove per ogni campagna: il probe rifiuta di sovrascrivere un
report esistente. Per un'altra scheda impostare `CUDA_VISIBLE_DEVICES` prima
del comando. Entrambe le gambe devono usare gli stessi pacchetti, sorgenti e
impostazioni; la selezione CPU/CUDA viene fatta dallo script prima degli import.
Non lanciare contemporaneamente le due gambe per un confronto di prestazioni.

Il probe produce `report.json`, `values.npz`, `run.log`, dati RV e configurazione
sintetica per ciascuna gamba. Registra hash dei sorgenti e degli input, versioni,
provenienza delle installazioni Git, backend/device/x64, variabili di ambiente,
seed, warmup e tutti i campioni temporali. Il confronto verifica l'hash NPZ e
rifiuta versioni/sorgenti/input incompatibili; non riporta speedup se fallisce
la parità o se la gamba CUDA ricade sul percorso scalare.

Copertura numerica prevista: RV su una griglia di eccentricità, RV apodizzate,
effemeridi da mean longitude e Tc, transito circolare/quadratico con esposizione,
trend cubico, ESP con e senza termine derivativo (`nharm=4`), tinygp Matern32,
container RV reale con parser, log-probabilità e blob prior, righe fuori dominio,
throughput emcee scalare e automatico. I timing includono il completamento e la
materializzazione host dei risultati; il primo richiamo misurato è separato dai
richiami caldi ma non va interpretato come una misura isolata di compilazione.
I GP del probe sono limitati a 256 punti per evitare un benchmark denso enorme.

Non sono coperti tutti i kernel tinygp, tutte le parametrizzazioni di massa/
inclinazione/Tc, il wiring dei modelli ESP multi-dataset, dynesty multiprocesso,
la convergenza di posteriori reali o il pool results. La superficie ESP temporizzata
corrisponde all'ultimo dei due casi di coefficienti (beta=0.3); entrambi i valori
sono conservati per la parità. Lo strumento è una base riproducibile, non una
certificazione anticipata di funzionalità non eseguite.

Per le misure di fit reali, la guida fornisce comandi separati con
`JAX_PLATFORMS=cpu` / `cuda`, `gpu_workers: 1`, output distinti e `/usr/bin/time`.
Conservare dati, configurazioni, seed e log dei sampler; distinguere il percorso
F-batch da quello GP/scalare e il tempo del fit da quello di `pyorbit_results`.

## Riproduzione storica

Il riferimento immutabile è il head della PR #96:
`dd27902683502367265b3d96437a40fe1b0bc7a7`, merge `32dcd1a`.
La guida include i comandi per un worktree separato, ambiente Python 3.11,
installazione dell'extra storico e lancio dei probe B1/B3/B4/B5/B6,
`gpu_perf_surfaces.py` e `emcee_v2_ab.py`.

Il driver `gpu_clean_run.sh` contiene davvero nomi conda e percorsi privati
hardcoded: l'affermazione della PR secondo cui tutto fosse parametrizzabile
non è sufficiente. `OUT`, `REPS`, `WARMUP` sono overridable, ma per il driver
completo servono modifiche locali ai nomi degli ambienti e al percorso dei dati.
I dati/configurazioni originali Kepler-63b e i raw artifact della campagna non
sono stati forniti. Il vecchio driver Kepler-63b può inoltre aggiornare JAX se
manca l'ambiente conda: non usarlo per ricostruire lo stack storico senza prima
predisporre e registrare quell'ambiente.

## Verifiche effettivamente eseguite

- Tutti i 7 file preesistenti modificati hanno una base con hash Git blob
  identico al file recuperato dal commit remoto fissato.
- `git apply --check` e applicazione riuscita in un worktree locale pulito.
- `git apply --reverse --check` riuscito dopo l'applicazione.
- `git diff --check` riuscito, nessun errore di whitespace.
- Compilazione dei quattro file Python modificati/aggiunti riuscita.
- 14 test locali riusciti sul worktree dopo l'applicazione della patch:
  diagnostica senza GPU, CPU no-op, gate e sottoclassi, backend di default errato,
  fallback Batman, version gate emcee, blob prior per likelihood non finite,
  mappatura allowlist/alias, confronti con NaN/infinito/forme incompatibili,
  rifiuto della versione Python errata e della provenienza diversa,
  emissione di rapporti temporali solo dopo tutti i confronti numerici riusciti.
- Invocazione CPU del probe su Python 3.12 rifiutata correttamente, exit 1.

Questi test non caricano un backend CUDA e non dimostrano parità numerica sul
nuovo stack. L'errore scientifico latente del solver Kepler a un solo aggiornamento
resta documentato e invariato; parità CPU/GPU non significa accuratezza assoluta.

## Fonti primarie consultate

I percorsi PyORBIT seguenti sono stati letti nella snapshot del commit fissato,
non dedotti dalla documentazione precedente:

- [pyproject.toml](https://github.com/LucaMalavolta/PyORBIT/blob/a5685f102415b96d54c453d2b77c88e7714fbd7d/pyproject.toml), `requirements.txt`, `extra_requirements.txt`.
- [Guida GPU originale](https://github.com/LucaMalavolta/PyORBIT/blob/a5685f102415b96d54c453d2b77c88e7714fbd7d/docs/gpu_usage.md).
- [gpu_backend.py](https://github.com/LucaMalavolta/PyORBIT/blob/a5685f102415b96d54c453d2b77c88e7714fbd7d/pyorbit/common/gpu_backend.py) e [model_definitions.py](https://github.com/LucaMalavolta/PyORBIT/blob/a5685f102415b96d54c453d2b77c88e7714fbd7d/pyorbit/model_definitions.py).
- Launcher, `pyorbit/__init__.py`, `pyorbit/pyorbit_run.py`, `pyorbit/pyorbit_results.py`, input parser e container.
- Modelli Kepler, batman, transito astratto, ESP mono/multidimensionale, tinygp, trend e modelli scalari; kernel `kepler_exo_jax.py`, `transit_gpu.py`, `esp_gpu.py`.
- [emcee](https://github.com/LucaMalavolta/PyORBIT/blob/a5685f102415b96d54c453d2b77c88e7714fbd7d/pyorbit/samplers/pyorbit_emcee.py), [dynesty](https://github.com/LucaMalavolta/PyORBIT/blob/a5685f102415b96d54c453d2b77c88e7714fbd7d/pyorbit/samplers/pyorbit_dynesty.py), [dynesty_pool](https://github.com/LucaMalavolta/PyORBIT/blob/a5685f102415b96d54c453d2b77c88e7714fbd7d/pyorbit/samplers/dynesty_pool.py), sampler alternativi e `pyorbit_getresults.py`.
- [PR #96](https://github.com/LucaMalavolta/PyORBIT/pull/96), descrizione/discussione e strumenti storici al relativo head, inclusi clean driver e driver Kepler-63b.
- [Pool di dynesty 3.1.0](https://github.com/joshspeagle/dynesty/blob/v3.1.0/py/dynesty/pool.py), per confermare il contesto spawn.
