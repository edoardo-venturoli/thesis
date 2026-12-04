### English Version
# Geometric numerical integration of Hamiltonian systems

Bachelor's thesis in Mathematics, University of Milano-Bicocca (academic year 2024/25).
Supervisor: Prof. Alessandro Russo.

A comparison between classical numerical methods and methods that preserve the geometric structure of the problem (symplectic integrators and projection methods onto invariants), applied to two celestial mechanics problems. All code is written in MATLAB.

## Problems
- **Kepler problem** (also in its perturbed version): the Hamiltonian and the angular momentum are first integrals.
- **Outer Solar System**: the Sun, Jupiter, Saturn, Uranus, Neptune and Pluto, with time in days and distances in astronomical units.

## Methods
- Explicit Euler
- Symplectic Euler
- Projection method onto invariants, standard and symmetric, projecting onto the Hamiltonian H and the angular momentum L (Lagrange multiplier system solved at every step)

## Main results
- **Kepler**: explicit Euler spirals the orbit outwards and the energy error grows linearly. Symplectic Euler keeps the energy error small and bounded, even with a time step 100 times larger (h = 0.05 versus h = 0.0005 on [0, 200]).
- **Perturbed Kepler**: projecting onto the energy alone is not enough to recover physically correct behaviour for explicit Euler. The joint projection onto H and L is needed.
- **Outer Solar System** (h = 10 days for explicit Euler, h = 100 for symplectic Euler, t ∈ [0, 200,000] days): with explicit Euler, Jupiter approaches Saturn and pushes it out of the orbital plane, while symplectic Euler keeps globally stable trajectories. With the joint projection onto H and L, explicit Euler also improves considerably.
- A run over 200 million days (about 547,945 years) confirms the same behaviour, with a slight degradation for the outermost planets.
- For the Solar System, the system used for the projection onto H and L is ill-conditioned: I added a regularisation of order 10^-6.83, so the constraints are satisfied only up to this tolerance.

Conclusion of the thesis: the quality of a numerical solution depends not only on the order of the method, but above all on preserving the geometric structure of the problem.

## Repository structure

- `[kepler_*.m]`: Kepler problem (explicit, symplectic)
- `[perturbed_kepler_*.m]`: perturbed Kepler problem, with and without projection
- `[solar_system_*.m]`: outer Solar System
- `[hamiltoniana_kepler.m]`, `[ang_mom_kepler.m]`: helper functions
- `figures/`: orbit plots and energy error plots
- `thesis.pdf`: full text (in Italian)

## How to run

Open a script in MATLAB and run it. The parameters (time step `h`, time interval `t`, eccentricity `e`) are set at the top of each file.

## Author

Edoardo Venturoli

### Italian Version
# Integrazione geometrico-numerica di sistemi Hamiltoniani

Tesi triennale in Matematica, Università degli Studi di Milano-Bicocca (a.a. 2024/25).
Relatore: Prof. Alessandro Russo.

Confronto tra metodi numerici classici e metodi che preservano la struttura geometrica del problema (integratori simplettici e metodi di proiezione sugli invarianti), applicati a due problemi di meccanica celeste. Tutto il codice è in MATLAB.

## Problemi
- **Problema di Keplero** (anche nella versione perturbata): Hamiltoniana e momento angolare sono integrali primi.
- **Sistema Solare esterno**: Sole, Giove, Saturno, Urano, Nettuno e Plutone, con tempo in giorni e distanze in unità astronomiche.

## Metodi
- Eulero esplicito
- Eulero simplettico
- Metodo di proiezione sugli invarianti, standard e simmetrico, con proiezione sull'Hamiltoniana H e sul momento angolare L (sistema di moltiplicatori di Lagrange risolto a ogni passo)

## Risultati principali
- **Keplero**: l'Eulero esplicito fa spiraleggiare l'orbita verso l'esterno e l'errore sull'energia cresce linearmente. L'Eulero simplettico mantiene l'errore sull'energia limitato e piccolo, anche con un passo 100 volte più grande (h = 0,05 contro h = 0,0005 su [0, 200]).
- **Keplero perturbato**: la proiezione sulla sola energia non basta a recuperare un comportamento fisico corretto per l'Eulero esplicito. Serve la proiezione congiunta su H e L.
- **Sistema Solare esterno** (h = 10 giorni per l'Eulero esplicito, h = 100 per il simplettico, t ∈ [0, 200 000] giorni): con l'Eulero esplicito Giove si avvicina a Saturno e lo spinge fuori dal piano orbitale, mentre l'Eulero simplettico mantiene traiettorie globalmente stabili. Con la proiezione congiunta su H e L anche l'esplicito migliora molto.
- Una prova su 200 milioni di giorni (circa 547 945 anni) conferma lo stesso comportamento, con un leggero degrado sui pianeti più esterni.
- Nel caso del Sistema Solare, il sistema per la proiezione su H e L è mal condizionato: ho aggiunto una regolarizzazione dell'ordine di 10^-6,83, quindi i vincoli sono rispettati solo entro questa tolleranza.

Conclusione della tesi: la qualità di una soluzione numerica non dipende solo dall'ordine del metodo, ma soprattutto dal rispetto delle strutture geometriche del problema.

## Struttura del repository

- `[kepler_*.m]`: problema di Keplero (esplicito, simplettico)
- `[kepler_perturbato_*.m]`: Keplero perturbato, con e senza proiezione
- `[sistema_solare_*.m]`: Sistema Solare esterno
- `[hamiltoniana_kepler.m]`, `[ang_mom_kepler.m]`: funzioni di supporto
- `figures/`: grafici delle orbite e degli errori sull'energia
- `tesi.pdf`: testo completo

## Come eseguire

Apri uno script in MATLAB e lancialo. I parametri (passo `h`, intervallo `t`, eccentricità `e`) sono all'inizio di ogni file.

## Autore

Edoardo Venturoli
