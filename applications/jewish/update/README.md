# What the historical surveys changed

The [main network](outputs/panel.jsonl) adds 17 segments between two people buried on Hvar, Croatia, around 300–500 CE. This pair served as a positive control. Neither person has a qualifying route from the 28 medieval starting people. The number of modern participants whose intervals continue through at least one measured historical link therefore stays at 122.

A separate [exploratory panel](outputs/exploratory.jsonl) asks what shorter segments could add. Four more historical people become reachable. Only one of the four receives a modern interval. Two pairs from the Bray study reach the same 6.74-centimorgan stretch on chromosome 16 through an individual buried at Erfurt (I14741) and a comparison individual from Centocelle, Rome (R51, 1–400 CE). Of the four modern participants, three had no previous extension. Both paths concern one historical segment in a comparison sample. Shared population history, background sharing and the identity of the chromosome copy remain open.

## What changed between surveys

The earlier survey (4b) became available for use after the forecast evaluation. The later survey (4d) examined seven additional genomes. This [comparison](outputs/comparison.tsv) keeps the same 28 medieval origins, 1,916 public participants and 1,566 initial entries throughout. Of those participants, 619 had an eligible starting interval. Each historical step moves to an equal or earlier mean date. Modern placement also requires physical overlap and at least four centimorgans (cM) on the same chromosome throughout.

| Evidence used | Historical segments | Historical pairs | People reached from 28 origins | Modern participants with an extension | Modern pairs | Extended intervals |
|---|---:|---:|---:|---:|---:|---:|
| Original | 122 | 69 | 28 | 122 | 103 | 110 |
| Main through 4b | 139 | 70 | 28 | 122 | 103 | 110 |
| Exploratory through 4b | 143 | 73 | 31 | 125 | 105 | 112 |
| Main through 4d | 139 | 70 | 28 | 122 | 103 | 110 |
| Exploratory through 4d | 144 | 74 | 32 | 125 | 105 | 112 |
| Diagnostic ceiling | 160 | 83 | 39 | 125 | 105 | 112 |

The [new historical evidence](outputs/admitted.tsv) includes a fifth short segment within the Hvar pair. The three earlier exploratory links into the medieval network all involve comparison individuals, two in Rome and one in Vranas, Greece. The newer surveys add a link between the Erfurt daughter (I13869) and the individual at Blatné in present-day Slovakia (I12991, 709–880 CE). This 8.92 cM stretch was the only one of six new cross-era candidates to pass on both sets of markers. Her father's longer match passed on the first set alone.

Of 26 [intervals arriving at the daughter](outputs/intersections.tsv), two are on chromosome 9. They end by 29 cM. The Blatné match begins at 80.71 cM. The separate study of a reconstructed chromosome pattern in 272 modern controls asked a different question. Its two closest matches supply no starting intervals in this fixed Behar and Bray comparison.

The ceiling accepts all 38 new source-supported segments with adequate coverage and quality for a diagnostic calculation, including 16 that failed the split test. Even then the same number of modern intervals continue. The limiting factor here is where the existing modern intervals land. The ceiling is conditional on the measured surveys and fixed starts. Only the main and exploratory panels are saved.

The [search from each historical person](outputs/reach.tsv), [combined paths](outputs/routes.tsv), [participant results](outputs/participants.tsv) and [surviving intervals](outputs/intervals.tsv) distinguish the two search modes. The participant results include individual directed searches for every registered participant in each of the three saved releases, including the original. The other scenarios use the joint placement calculation and historical expansion only.

## Continuing the search

Of 1,020 distinct genome-wide surveys, 851 met the coverage requirement on both sides. The [nine corresponding nominations](outputs/retired.tsv) in the original panel had no overlap with a measured segment of at least 6 cM. Three were reserved for the forecast. Six previously available nominations closed, reducing the immediate choices from 296 to 290. For the [worked example](outputs/example.tsv), Bray participant B0010 still has five entries, and both proposed comparisons have been answered. The person from Blatné reappeared with a different Erfurt burial on a different chromosome.

The [six open requests](outputs/batch.tsv) retain the same people, assays and windows. The [crosswalk](outputs/handoff.tsv) identifies the previous and current request codes. Use the current [pairs](outputs/pairs.tsv) and [samples](outputs/samples.tsv) for further work. The [additional six choices](outputs/preview.tsv) show what a twelve-slot search would select at present. They await a separate decision to measure them.

The active main register on Project Space is `work/jewish-10.sqlite`. Keep the original `work/jewish.sqlite` with the original panel. To reproduce the handoff from a register that still has exactly the original six pending requests, use the first command below. The second command previews discovery once the handoff is complete, and the third reads the exploratory panel without a register.

```bash
python3 -B -m applications.jewish.update.handoff work/jewish.sqlite work/jewish-10.sqlite
python3 -B -m genetic_network expand applications/jewish/update/outputs/panel.jsonl --state work/jewish-10.sqlite
python3 -B -m genetic_network placements applications/jewish/update/outputs/exploratory.jsonl
```

The handoff stops if the history has advanced. A new installation can start directly with the main panel and a new register. Use the original register only for historical replay. Continue the current six comparisons once, with their current release identifiers.

## Reproduction and limits

The [input record](outputs/inputs.tsv) fixes the original application and the [survey files](evidence/manifest.tsv) at public study revision `84b17c9`. The study [source inventory](evidence/inputs.tsv) records the underlying measurements. The importer reconciles direct assay identifiers, keeps the 14 newly represented eligible people outside the starting set, and releases the four reserved people in the successor. It repeats the two marker decisions from [saved counts](evidence/counts.tsv) and checks them against the [pair outcomes](evidence/review.tsv).

The main reader requires 12 cM. A separate retrospective reader accepts lengths from 6 to under 12 cM with the same count, mismatch and transversion requirements. Both require the source checks and passing votes from both partitions. The historical observations may have contributed to imputation and nomination. The two votes measure consistency within those data. They cannot establish independent replication, a particular ancestor or a migration path. The operational protocol for incoming measurements is unchanged.

Run `python3 -B verify.py` at the repository root to rebuild the releases and searches in temporary storage. Add `--source ../jewish-genetics` to compare each imported file with the pinned source revision. For a separate output directory run `python3 -B -m applications.jewish.update.replay --out work/rebuilt-10`.
