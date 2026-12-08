# Smith–Waterman: read mapping

Početni C++ projekat za temu **P21: Sequence Alignment and Read Mapping**. Program računa lokalno poravnanje svakog read-a prema jednoj referentnoj sekvenci. Za svaki read ispisuje najbolji score i interval poravnanja.

## Implementacije

- `auto` (podrazumijevani režim): na ARM64 koristi OpenMP i NEON. Bira `simd-omp` za paralelizam između readova ili `simd-wavefront` kada raspoređivanje pločica može bolje popuniti niti. Na drugim arhitekturama bira `wavefront` ili `batch`.
- `full`: direktna Smith–Waterman DP matrica. Jednostavna referentna verzija, sa `O(nm)` memorije po read-u.
- `rolling`: ista rekurencija, ali čuva samo prethodni i trenutni red DP matrice. Ovo je sekvencijalna memorijska optimizacija i koristi `O(m)` memorije po read-u.
- `trace`: rolling score redovi uz 2-bitni smjer za svaku DP ćeliju; početne koordinate se dobiju naknadnim traceback prolazom. Time se izbjegava propagiranje koordinata kroz svaku ćeliju, uz `O(nm)` bitova traceback memorije.
- `wavefront`: tiled wavefront Smith–Waterman za paralelno računanje jednog read-a na više CPU threadova. Pločica ulazi u bounded ready queue čim završe njene sjeverna i zapadna zavisnost; rezultat i traceback smjerovi su isti kao u `trace` modu.
- `batch`: persistent worker pool dijeli nezavisne readove između CPU threadova, a svaki worker računa svoj read `trace` kernelom. Ovo izbjegava pokretanje wavefront worker grupe za svaki kratki read.
- `simd`: ARM NEON inter-sequence SIMD. Sigurna 16-bitna putanja obrađuje osam readova jednom 128-bitnom instrukcijom; duže sekvence ili veći scoring koriste 32-bitni kernel od četiri lane-a. Read-ovi se prije grupisanja sortiraju po dužini, a njihove baze se transponuju u lane raspored radi vektorizovanog poređenja.
- `simd-omp`: hibridni ARM NEON + OpenMP režim. OpenMP raspoređuje grupe od osam readova kada score i koordinate stanu u 16 bita, odnosno grupe od četiri reada na 32-bitnoj putanji. Nepotpuna grupa koristi isti SIMD kernel uz maskirane lane-ove.
- `simd-wavefront`: hibrid za jedan ili nekoliko dugih readova. Readovi se obrađuju u paralelnim OpenMP timovima koji dijele istu read-only referencu; unutar svakog read-a taskovi raspoređuju pločice po sjevernim i zapadnim zavisnostima. NEON računa osam anti-dijagonalnih ćelija sa sigurnim 16-bitnim scoreom, a četiri ćelije sa 32-bitnim scoreom u ostalim slučajevima. Traceback smjerovi ostaju zapakovani po 2 bita. Broj paralelnih readova je ograničen da traceback matrice koriste najviše približno 512 MiB zajedno.

## Verzije algoritma

- **v1.0.0 — `full`**: sekvencijalna puna DP matrica i početna referentna implementacija.
- **v1.1.0 — `rolling`**: sekvencijalno računanje sa rolling redovima i manjom memorijskom potrošnjom.
- **v1.2.0 — `trace`**: single-read optimizacija sa kompaktno zapakovanim traceback smjerovima.
- **v1.3.0 — `trace`**: smjerovi se pakuju po redovima, bez početnog nuliranja traceback buffera.
- **v1.4.0 — `trace`**: raw pointer pristupi u kernelu i traceback pakovanje po blokovima od četiri ćelije.
- **v1.5.0 — `wavefront`**: paralelno računanje pločica unutar jednog read-a, uz worker pool i traceback kompatibilan s `trace`.
- **v1.6.0 — `wavefront`**: uklonjene globalne barijere između anti-dijagonala; pločice se pokreću čim se završe njihovi preduslovi.
- **v1.7.0 — `batch`**: nezavisni readovi se raspoređuju na jedan pool threadova, uz `trace` računanje po readu. Snimak ove iteracije je commit `538379f`.
- **v2.0.0 — OpenMP + SIMD**: `simd-omp` raspoređuje grupe readova preko OpenMP-a i računa ih ARM NEON-om uz jedan DP red po grupi. `simd-wavefront` raspoređuje pločice preko OpenMP taskova i vektorizuje ćelije unutar poravnanja. `auto` bira režim prema obliku ulaza.
- **v2.1.0 — završni `auto` na ARM64**: automatski izbor koristi OpenMP i NEON za svaki oblik ulaza. Paralelizam ide između grupa readova ili preko readova i pločica. Za široke 32-bitne batch ulaze može čuvati DP stanje po dužini reada.

Ove verzije označavaju algoritamske varijante; `full`, `rolling` i `simd` su već prisutni u početnom Git commitu. `simd` obrađuje više read-ova zajedno i zato nije dio single-read serije.

Detaljan govorni tekst, objašnjenje bottleneckova i pitanja za odbranu su u [prezentacijskom vodiču](docs/prezentacija-rad-bs.md).

Apple CPU profili i rezultati single-read iteracija v1.1.0–v1.6.0 su u [profiling izvještaju](docs/profiling-v1.1.0.md). Na testiranom read-u od 10 kbp, uklanjanje wavefront barijera u v1.6.0 je oko 1.25× brže od v1.5.0. Izvještaj sadrži i sweep tile dimenzija te memorijski svjesne automatske postavke. `sample` profil ne daje hardverske brojače za memorijske stallove; za Instruments trace potreban je puni Xcode, dok je na ovoj mašini dostupan samo Command Line Tools.

Ranije poređenje izmjerilo je 0,393 s za wavefront i 1,027 s za batch na četiri 10 kbp read-a. Stariji wavefront i batch RSS podaci su u [Apple sample sažetku](docs/apple-profiler-samples/README.md).

Tabela wall/DP vremena, GCUPS-a, CPU zauzeća, peak RSS-a, VM brojača i profiler wait uzoraka za v1.0.0–v1.7.0 je u [Apple sample sažetku](docs/apple-profiler-samples/README.md).

`full`, `rolling` i `trace` računaju jedan DP po read-u sekvencijalno. `wavefront` dijeli jedan DP na pločice koje rade čim su zavisnosti gotove. `simd-wavefront` raspoređuje male grupe readova u odvojene OpenMP timove, a unutar svakog DP-a NEON obrađuje anti-dijagonale. `simd-omp` raspoređuje nezavisne SIMD grupe putem OpenMP-a. Oba režima dijele read-only referencu između niti. `batch` raspoređuje nezavisne readove preko `std::thread`. Sve implementacije računaju `O(nm)` DP ćelija po read-u. SIMD ubrzanje je dostupno na ARM64 NEON procesorima.

Koristi se lokalno poravnanje s linearnom gap kaznom. Podrazumijevane vrijednosti su `match=2`, `mismatch=-1`, `gap=-2`. Koordinate su 0-based i half-open. Program vraća score i intervale, ali ne rekonstruiše traceback putanju niti CIGAR string. Ulazni format je FASTA; referentni fajl mora imati tačno jednu sekvencu.

## Organizacija koda

- `src/main.cpp` bira režim i pokreće poravnanje.
- `src/io.cpp` učitava FASTA, obrađuje opcije i priprema CSV.
- `src/scalar.cpp` sadrži sekvencijalne implementacije, a `src/batch.cpp` raspoređuje nezavisne readove.
- `src/wavefront.cpp` sadrži paralelni wavefront sa `std::thread`.
- `src/simd_batch.cpp` obrađuje grupe readova pomoću NEON-a i OpenMP-a.
- `src/simd_wavefront.cpp` sadrži OpenMP zadatke i NEON računanje unutar pločica.
- `src/types.h` i `src/alignment.h` definišu zajedničke tipove i interfejse.

## Izgradnja

Potrebni su CMake 3.16+, C++17 kompajler i OpenMP podrška. Na macOS-u instaliraj CMake i OpenMP runtime:

```sh
brew install cmake libomp
```

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DOpenMP_ROOT="$(brew --prefix libomp)"
cmake --build build -j
```

Na Linuxu CMake obično sam pronađe OpenMP koji dolazi uz GCC; ako je OpenMP instaliran na nestandardnoj lokaciji, postavi odgovarajući `OpenMP_ROOT`.

## Pokretanje svih iteracija za prezentaciju

`scripts/demo_versions.py` kompajlira i pokreće v1.0–v2.1 nad istim FASTA fajlovima i scoring parametrima. Snimljene verzije uzima iz Gita bez promjene trenutne grane. Opcije `final-auto` i `final-simd-omp` grade trenutne module iz `src/`.

Za uporedivi benchmark iz izvještaja prvo napravi fiksni ulaz:

```sh
python3 scripts/generate_benchmark.py --output-dir build/presentation-data \
  --reference-length 100000 --read-count 800 --read-length 160 \
  --substitutions 5 --seed 21021
```

Zatim kompajliraj sve verzije i pokreni ih jednu po jednu:

```sh
python3 scripts/demo_versions.py \
  --reference build/presentation-data/reference.fa \
  --reads build/presentation-data/reads.fa \
  --output-dir build/presentation-versions --repeats 1
```

Skripta na kraju ispiše prvo poravnanje svake verzije i tabelu vremena, DP vremena, GCUPS-a, CPU vremena/zauzeća, peak RSS-a, IPC-a i provjere jednakosti izlaza. Puni CSV izlaz svakog read-a i `/usr/bin/time -l` logovi ostaju u `build/presentation-versions/results/`; sažetak je `summary.csv`. Za brzu probu možeš koristiti `examples/reference.fa` i `examples/reads.fa`, ali su toliko mali da vrijeme nije korisno za poređenje.

Za jednu određenu verziju, dodaj `--versions`:

```sh
python3 scripts/demo_versions.py --reference build/presentation-data/reference.fa \
  --reads build/presentation-data/reads.fa --versions v1.4.0
```

Ili koristi Bash helper koji samo gradi i pokreće izabranu verziju:

```sh
scripts/run_version.sh v1.4.0 \
  build/presentation-data/reference.fa build/presentation-data/reads.fa
```

Zamijeni `v1.4.0` s oznakom željene verzije. `v2.1.0` koristi završni `auto` iz Git taga, a `v1.7.0-batch` pokreće `batch` iz commita `538379f`. Za radni kod koristi `final-auto` ili `final-simd-omp`. Bash helper ispisuje CSV rezultate i `/usr/bin/time -l` log. Python runner zapisuje CSV po verziji, parsira CPU i RSS podatke i pravi zbirni CSV.

Samo build bez pokretanja:

```sh
python3 scripts/demo_versions.py --build-only --output-dir build/presentation-versions
```

Kasnije pokreni već izgrađene binarne fajlove sa drugim ulazima uz `--run-only`, `--reference` i `--reads`. Opcije `--match`, `--mismatch`, `--gap`, `--threads` i `--repeats` mogu se podesiti; podrazumijevani scoring je `2, -1, -2`, a `--threads 0` znači automatski broj threadova.

## Pokretanje

```sh
./build/sw_mapper --reference examples/reference.fa --reads examples/reads.fa --mode auto
./build/sw_mapper --reference examples/reference.fa --reads examples/reads.fa --mode rolling
./build/sw_mapper --reference examples/reference.fa --reads examples/reads.fa --mode full
./build/sw_mapper --reference examples/reference.fa --reads examples/reads.fa --mode trace
./build/sw_mapper --reference examples/reference.fa --reads examples/reads.fa --mode wavefront --threads 0
./build/sw_mapper --reference examples/reference.fa --reads examples/reads.fa --mode batch --threads 0
./build/sw_mapper --reference examples/reference.fa --reads examples/reads.fa --mode simd
./build/sw_mapper --reference examples/reference.fa --reads examples/reads.fa --mode simd-omp --threads 0
./build/sw_mapper --reference examples/reference.fa --reads examples/reads.fa --mode simd-wavefront --threads 0
```

Za `wavefront`, `batch`, `simd-omp` i `simd-wavefront`, `--threads 0` bira broj radnika automatski. Na ARM64 `auto` koristi `simd-wavefront` za referencu od najmanje 20 kbp i readove od najmanje 32 bp kada ima malo SIMD grupa u odnosu na broj dostupnih niti. Granica je četvrtina niti za kraće readove ili polovina za readove od najmanje 512 bp, uz najmanje jednu grupu. Jedan dugi read koristi `simd-wavefront` i sa jednom niti. Ostali ulazi koriste `simd-omp`, čiji broj aktivnih niti zavisi od broja grupa.

`--tile-rows` i `--tile-columns` važe za oba wavefront režima. Obični wavefront podrazumijevano bira 8/16/64 redova, a SIMD wavefront 8/32/64/128/192 prema dužini read-a. SIMD wavefront koristi 2048 kolona za readove do 512 bp, 1024 za duže readove uz reference kraće od 200 kbp, i 4096 za duže readove uz reference od 200 kbp naviše. Ručno zadana širina mora biti višekratnik broja 4.

Opcije bodovanja:

```sh
./build/sw_mapper --reference examples/reference.fa --reads examples/reads.fa \
  --mode rolling --match 2 --mismatch -1 --gap -2
```

Rezultati su CSV na stdout. Vrijeme računanja i procijenjeni GCUPS ispisuju se na stderr; mjerenje ne uključuje parsiranje FASTA fajlova ni CSV ispis. Koristi Release build i isti ulaz/scoring za poređenje režima.

## Apple performance sampling

Na macOS-u `scripts/profile_apple_counters.py` snima `powermetrics` CPU/frekvenciju i per-process IPC uz `/usr/bin/time -l` instrukcije, cikluse, RSS i page brojače. Pokreni ga iz terminala preko `sudo`; mjeri se ciljna komanda kao trenutni korisnik:

```sh
sudo python3 scripts/profile_apple_counters.py \
  --output-dir build/performance-counters/auto \
  -- ./build/sw_mapper --reference build/single-profile-data/reference.fa \
  --reads build/single-profile-data/reads.fa
```

Izlazi se čuvaju u navedenom direktoriju. Uzorkovanje je sistemsko, pa je najbolje mjeriti workload-e koji traju barem nekoliko intervala od 50 ms. `powermetrics` ne izlaže cache misses ili RAM-stall cikluse. Apple Instruments `CPU Counters` instrument zahtijeva punu Xcode instalaciju; aktivan Command Line Tools direktorij trenutno nema `xctrace` podršku.

## Poređenje i mjerenje

`batch` znači da svaki radnik uzme drugi read i sam ga računa sekvencijalnim `trace` kernelom. `wavefront` dijeli pločice jednog read-a između radnika. `simd-wavefront` raspoređuje readove u OpenMP timove. Unutar read-a taskovi dijele rubne scoreove, a NEON računa 8×16-bitne ili 4×32-bitne ćelije po vektoru. Timovi čitaju istu referencu iz zajedničke memorije.

`auto`, `full`, `rolling`, `trace`, `wavefront`, `simd`, `simd-omp`, `simd-wavefront` i `batch` trebaju dati identične score-ove i koordinate. `simd-wavefront` koristi 8-lane 16-bitni ili 4-lane 32-bitni NEON score, pa zadržava SIMD i kod višeg scoringa. `full` koristi mnogo memorije, pa ga pokreći samo nad malim ulazima. Za batch poređenje pokreni:

```sh
python3 scripts/generate_benchmark.py --output-dir build/benchmark-data
python3 scripts/benchmark.py --binary build/sw_mapper \
  --reference build/benchmark-data/reference.fa \
  --reads build/benchmark-data/reads.fa --repeats 7
```

`scripts/benchmark.py` provjeri identičnost CSV izlaza, zagrije režime i rotira redoslijed mjerenja. Dodaj `simd-wavefront` u `--modes` da ga porediš nad batch ulazom. Za fokus na jedan read koristi `scripts/benchmark_single.py`; `--include-wavefront` i `--include-simd-wavefront` dodaju paralelne putanje u poređenje. Vrijeme u programu obuhvata DP računanje i alokacije, ali ne uključuje učitavanje FASTA ni ispis. Zabilježi CPU, kompajler, build zastavice, veličine sekvenci i broj ponavljanja.

```sh
python3 scripts/generate_benchmark.py --output-dir build/single-read-data \
  --reference-length 100000 --read-count 1 --read-length 160 \
  --substitutions 5 --seed 21021
python3 scripts/benchmark_single.py --binary build/sw_mapper \
  --reference build/single-read-data/reference.fa \
  --reads build/single-read-data/reads.fa --repeats 7
```

Poređenje `wavefront` moda sa sekvencijalnim `trace` izlazom može se pokrenuti ovako:

```sh
python3 scripts/benchmark_single.py --binary build/sw_mapper \
  --baseline-binary build/releases/sw_mapper-v1.4.0 --trace-only \
  --include-wavefront --reference build/single-read-data/reference.fa \
  --reads build/single-read-data/reads.fa --repeats 7
```

Za poređenje `wavefront` verzija kroz benchmark skriptu, dodaj `--baseline-mode wavefront` uz prethodnu verziju:

```sh
python3 scripts/benchmark_single.py --binary build/profile-release/sw_mapper \
  --baseline-binary build/releases/sw_mapper-v1.5.0 \
  --baseline-mode wavefront --trace-only --include-wavefront \
  --reference build/single-profile-data/reference.fa \
  --reads build/single-profile-data/reads.fa --repeats 7
```

Za poređenje obje paralelne putanje unutar jednog read-a koristi `--include-wavefront --include-simd-wavefront`; `--trace-only` izbjegava alokaciju pune DP matrice:

```sh
python3 scripts/benchmark_single.py --binary build/sw_mapper --trace-only \
  --include-wavefront --include-simd-wavefront --threads 14 --repeats 5 \
  --reference build/single-read-data/reference.fa \
  --reads build/single-read-data/reads.fa
```

Na ovoj mašini (Apple M5 Pro, ARM64; Apple clang 21.0.0; CMake Release, `-O3 -DNDEBUG`) lokalni rolling/SIMD mjerni ciklus dao je:

| Režim | Medijana vremena | GCUPS |
|---|---:|---:|---|
| `rolling` | 0.356998 s | 0.344 |
| `simd` | 0.070865 s | 1.734 |

SIMD je na ovom konkretnom batchu bio **5.04× brži** od rolling verzije. Batch je sadržavao jednu referencu dužine 12,000 bp i 64 read-a dužine 160 bp, svaki s pet zamjena baza; sjeme generatora je `21021`. Rezultat je medijana deset mjerenja i važi za ovu mašinu i ulaz.

### SIMD + OpenMP poređenje

OpenMP niti čitaju istu referencu i upisuju rezultate u različite elemente izlaznog vektora. Svaka SIMD grupa ima svoj DP buffer. Kernel čuva jedan red ili kolonu scoreova i početnih koordinata, sa tri 128-bitna vektora po poziciji. Prije prepisivanja ćelije sačuva njenu staru vrijednost za narednu dijagonalu. Baze readova se unaprijed slažu po lane-ovima pa NEON vektorski radi i poređenje baza. Dinamički OpenMP raspored prvo nudi duže grupe.

Na prezentacijskom ulazu od 100 kbp i 800 × 160 bp, uz automatski broj niti, v2.1.0 je trajala 0,491 s prema 0,911 s za v2.0.0. Medijane tri Release mjerenja na Apple M5 Pro dale su isti CSV. Medijana peak RSS-a pala je sa 86,17 MiB na 3,81 MiB. Dužina DP buffera u tom ulazu prati 160 pozicija reada umjesto 100.000 pozicija reference. Sa četiri niti oba izdanja su bila oko 1,88 s uz raspored DP-a po redovima.

Sljedeća tabela bilježi uvođenje kernela za v2.0.0.

Tabela prikazuje medijane sedam Release mjerenja na Apple M5 Pro sa četiri niti, poslije zagrijavanja. Obje verzije `simd-omp` i `batch` dale su CSV identičan režimu `rolling`. Ulazi su generisani skriptom `generate_benchmark.py` sa sjemenom 21021 i pet supstitucija.

| Referenca i readovi | `batch` | Prethodni `simd-omp` | Novi `simd-omp` | Ubrzanje prema prethodnom |
|---|---:|---:|---:|---:|
| 32 kbp, 192 × 160 bp | 0,250 s | 0,159 s | 0,073 s | 2,18× |
| 100 kbp, 128 × 160 bp | 0,516 s | 0,797 s | 0,302 s | 2,64× |
| 32 kbp, 67 × 80–480 bp | 0,150 s | 0,259 s | 0,095 s | 2,72× |

Na ulazu od 100 kbp i 128 readova, `/usr/bin/time -l` izmjerio je u jednom pokretanju po verziji pad peak RSS-a sa 39,53 MiB na 21,11 MiB. Na prezentacijskom ulazu (100 kbp, 800 × 160 bp, `--threads 0`), novi `auto` izabrao je 32-bitni `simd-omp` i pao sa 0,907 s na 0,852 s. Medijane su iz sedam ponavljanja uz identičan CSV.

Ove komande generišu ulaz od 100 kbp, provjeravaju CSV i mjere trenutne režime.

```sh
python3 scripts/generate_benchmark.py --output-dir build/wide-batch \
  --reference-length 100000 --read-count 128 --read-length 160
python3 scripts/benchmark.py --binary build/sw_mapper \
  --reference build/wide-batch/reference.fa --reads build/wide-batch/reads.fa \
  --modes rolling batch simd simd-omp auto --threads 4 --repeats 7
```

#### Ranija mjerenja

Ova mjerenja koriste prethodni `simd-omp` kernel i prethodnu heuristiku za `auto`. Izvedena su u Release buildu na Apple M5 Pro ARM64 uz zagrijavanje i provjeru CSV-a.

| Referenca i readovi | `--threads` | `simd-omp` | `batch` | izbor `auto` |
|---|---:|---:|---:|---|
| 12 kbp; 64 × 160 bp | 0 | 0.0107 s | 0.0108 s | `batch` |
| 16 kbp; 96 × 80–240 bp | 0 | 0.0206 s | 0.0197 s | `batch` |
| 20 kbp; 16 × 1 kbp | 0 | 0.0955 s | 0.0275 s | `batch` |
| 32 kbp; 192 × 160 bp | 0 | 0.0635 s | 0.0727 s | `simd-omp` |
| 12 kbp; 64 × 160 bp | 4 | 0.0197 s | 0.0330 s | `simd-omp` |
| 16 kbp; 96 × 80–240 bp | 4 | 0.0472 s | 0.0656 s | `simd-omp` |

Vrijeme je medijana 3–10 ponavljanja. Za 16 dugih readova, jedan `/usr/bin/time -l` run izmjerio je peak RSS od **6.2 MiB** za `simd-omp` i **81.4 MiB** za `batch`, uz oko 3.5× sporije računanje hibridom.

### OpenMP taskovi + SIMD unutar readova

Ovaj režim paralelizuje i readove i pločice. Svaki read dobije OpenMP tim sa svojim taskovima, a svi timovi dijele istu read-only referencu. Task graf pokreće pločicu kada završe njene sjeverna i zapadna zavisnost. Unutar pločice NEON računa osam ćelija sa 16-bitnim scoreovima na istoj anti-dijagonali; ako score prelazi 16-bitni raspon, kernel koristi četiri 32-bitna lane-a. Traceback ostaje zapakovan u 2 bita po ćeliji. Istovremeni readovi su ograničeni na oko 512 MiB traceback smjerova.

| Ulaz | Threadovi | `wavefront` | `batch` | `simd-wavefront` | `auto` |
|---|---:|---:|---:|---:|---:|
| 4 × 1 kbp read; 20 kbp reference | 16 | 0.0209 s | 0.0231 s | 0.0076 s | 0.0074 s |
| 4 × 10 kbp read; 100 kbp reference | 0 | 0.4339 s | 1.0497 s | 0.2879 s | 0.2715 s |
| 1 × 10 kbp read; 100 kbp reference | 14 | 0.1238 s | — | 0.0889 s | 0.0846 s |

Mjerenja su na Apple M5 Pro ARM64, Release buildu. Prvi i treći red su medijane pet, a drugi tri ponavljanja. CSV izlazi su se poklopili kroz `wavefront`, `batch`, `simd-wavefront` i `auto`. Na četiri duga read-a je `auto` bio 1,60× brži od običnog wavefronta i 3,87× brži od batch moda. Jedan `/usr/bin/time -l` run `simd-wavefront` izmjerio je peak RSS od 582 MiB; kod ograničava samo traceback matrice na oko 512 MiB zajedno, dok dodatne memorije troše rubovi pločica i OpenMP timovi. Za male poslove `auto` zadržava postojeće putanje jer priprema taskova može pojesti SIMD dobitak.

## Poređenje s javnom sekvencijalnom implementacijom

Za nezavisno poređenje koristili smo sekvencijalnu klasu iz [giorgapost/smith-waterman-algorithm](https://github.com/giorgapost/smith-waterman-algorithm), commit `98660d57f818a1d18a6129c6e66947d598acf878` (GPL-3.0). Repo se kompajlira lokalno samo iz njegovih `Framework.cpp` i `SequentialImplementation.cpp` fajlova uz mali benchmark driver; paralelne implementacije se ne buildaju. Kod vanjskog projekta nije kopiran u ovaj repo.

Na istom skupu i scoring parametrima, medijane DP-fill vremena iz sedam mjerenja bile su:

| Implementacija | DP vrijeme | GCUPS | Poređenje s vanjskom sekvencijalnom |
|---|---:|---:|---:|
| Vanjska sekvencijalna, puna matrica | 0.392593 s | 0.313 | 1.00× |
| Naš `full` | 0.315261 s | 0.390 | 1.25× |
| Naš `rolling` | 0.356998 s | 0.344 | 1.10× |
| Naš `simd` (ARM NEON) | 0.070865 s | 1.734 | 5.54× |

Vanjski kod je koristio matricu `vector<vector<int>>`, bilježio sve ćelije s maksimalnim score-om i rekonstruisao traceback. Njegov objavljeni `calcCellsTime` mjeri punjenje DP matrice bez matrice alokacije; naši `dp_seconds` također zaustavljaju sat oko DP petlji, nakon što su scratch bufferi alocirani. Naše ćelije dodatno propagiraju početne koordinate. Zato ovo poređenje je bliže kernels-only poređenju, ali se implementacije ipak razlikuju u količini rada po ćeliji.

Provjera rezultata: svi 64 score-a su identični za `full`, `rolling` i `simd`, a svaki izabrani interval bio je među optimalnim intervalima vanjske implementacije za 64/64 read-a. Vanjski `totalTime` uključuje traceback i iznosio je 0.400892 s medijanom; ne poredi se direktno s našim vremenom jer naš alat ne konstruiše CIGAR/poravnate sekvence.

Ponovi online poređenje ovako nakon kloniranja izvora na zabilježeni commit:

```sh
git clone https://github.com/giorgapost/smith-waterman-algorithm build/online-source
git -C build/online-source checkout 98660d57f818a1d18a6129c6e66947d598acf878
python3 scripts/benchmark_online.py --binary build/sw_mapper \
  --online-source build/online-source \
  --reference build/benchmark-data/reference.fa \
  --reads build/benchmark-data/reads.fa --repeats 7
```

### Veći benchmark suite

Za tri dataset profila i mnogo ponavljanja pokreni:

```sh
git clone https://github.com/giorgapost/smith-waterman-algorithm build/online-source
git -C build/online-source checkout 98660d57f818a1d18a6129c6e66947d598acf878
python3 scripts/benchmark_suite.py --online-source build/online-source --repeats 7
```

Suite automatski izgradi CMake Release verziju, napravi determinističke podatke, provjeri rezultate svih četiriju implementacija i mjeri ih redom izmiješanim ponavljanjima. Profili rastu od 4 kbp reference i 64 read-a do 32 kbp i 192 read-a; srednji i veliki profil imaju promjenjive dužine read-ova radi mjerenja SIMD lane iskorištenja. Izvršena su 84 vremenska mjerenja, ukupno oko 44,45 milijardi DP ćelija. [Detaljni izvještaj](docs/benchmark-results.md), [sirovi podaci za svaki run](docs/benchmark-raw-results.csv), [sažeti CSV](docs/benchmark-summary.csv) i [peak RSS mjerenja](docs/benchmark-memory.csv) su verzionisani u repozitoriju.

U ovim mjerenjima NEON SIMD je bio najbrži u sva tri profila. Njegovo ubrzanje u odnosu na vanjski sekvencijalni kod palo je s 2.64× na malom profilu na 1.87× na velikom. `rolling` troši mnogo manje memorije od našeg `full` pristupa, ali nije bio brži u DP petlji na ovoj mašini. Veliki profil je imao peak RSS oko 1.28 GiB za `full`, naspram 3.44 MiB za `rolling` i 4.97 MiB za SIMD.

| Režim | Vrijeme | Memorija po read-u |
|---|---:|---:|
| `full` | `O(nm)` | `O(nm)` |
| `rolling` | `O(nm)` | `O(m)` |
| `simd` | `O(nm)` | `O(m)` po SIMD batchu |

Ovdje je `n` dužina read-a, a `m` dužina reference.

## Teorijski GPU dio

GPU implementacija nije dio projekta. Teorijski wavefront/tiling pristup i detaljniji CPU SIMD kontekst nalaze se u odvojenom `docs.md` dokumentu izvan git repozitorija.

## Izvor algoritma

Smith, T. F. & Waterman, M. S. (1981), “Identification of Common Molecular Subsequences”, *Journal of Molecular Biology*, 147(1), 195–197. [DOI: 10.1016/0022-2836(81)90087-5](https://doi.org/10.1016/0022-2836(81)90087-5).

CPU inter-sequence SIMD pristup je inspirisan Rognesom, “Faster Smith-Waterman database searches with inter-sequence SIMD parallelisation”, *BMC Bioinformatics* 12, 221 (2011). [DOI: 10.1186/1471-2105-12-221](https://doi.org/10.1186/1471-2105-12-221).
