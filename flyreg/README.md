# Borrador de regulones para Fruitfly-GEM

`regulons_fruitfly_draft.json` — 97 TFs, 1 074 genes metabolicos, 8 723 genes, 3 931 aristas
metabolicas, 30 464 totales, 301 KB. Mismo formato que `data/<slug>/regulons.json`.

**NO instalado en `data/fruitfly-gem/`**: las aristas no tienen signo (`meta.signed: false`) y
la maquinaria que depende del signo en `js/core/reginfer.js` trataria a todos los TFs como
activadores. Hay que condicionarla a `meta.signed` antes de publicarlo.

Como se construye: `python3 -I tools/flyreg/build_fly_regulons.py <workdir>`, con
`tflink_dmel_all.tsv` y `jaspar_dmel_tfs.json` en `<workdir>`. Las URLs y el razonamiento de
cada filtro estan en el docstring del script.

`testulm.mjs` — prueba de extremo a extremo: corre `ulm()` sobre el borrador con el log2FC de
Pe vs sacarosa de las ISCs de GSE253624. 97 TFs puntuados, 4 con q < 0.05.
