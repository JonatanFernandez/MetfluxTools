# Experimento importable: ISC/EB de *Drosophila*, regeneración inducida por daño (Bellec et al. 2026)

Réplica del montaje experimental del laboratorio Cordero como **sesión de MetfluxLive 1.4**,
afinada hasta donde llegan los datos publicados y verificada en la aplicación real antes de
escribirla. Sustituye a la versión del 7 dic 2026 (ahora en `superseded/`), que tenía tres
errores de hecho: el medio llevaba aminoácidos recortados ×10 sin fuente, la temperatura del
archivo termodinámico no era 310,15 K, y decía que no había `regulons.json` de mosca.

---

## 1. El experimento, tal como está publicado

**Bellec K, Carroll LR, Pennel KAF, Tian Y, Yu Y, Akan AB, Billard CV, Doleschall N, Cameron AR,
Herédia F, Gontijo AM, Ochocka-Fox AM, Blackmur JP, Din FVN, Dunlop MG, Edwards J, Myant K,
Hayashi R, Cordero JB.** *Non-gonadal PIWIL1/Aubergine drives regenerative and tumorigenic stem
cell proliferation and tumorigenesis in the intestine.* **Cell Reports 45(4): 117186 (26 mar 2026).**
doi:[10.1016/j.celrep.2026.117186](https://doi.org/10.1016/j.celrep.2026.117186) ·
PMID 41894395 · PMC13201213 · preprint bioRxiv 2024.11.04.621896.

RNA-seq: **GEO [GSE253624](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253624)**
(subserie de GSE253625, BioProject PRJNA1066368), 8 muestras GSM8024327–GSM8024334.
Los metadatos literales de GEO están en `geo/`.

| | |
|---|---|
| Tejido | intestino medio adulto, **ISC/EB aisladas por FACS** (Red Stinger bajo `escargot-Gal4`) |
| Genotipos | `esg-Gal4 × UAS-GFP` (control) · `esg-Gal4 × UAS-GFP; UAS-aub[RNAi]` (**VDRC #106999**) |
| Fondo / sexo / edad | Oregon R · **hembras** apareadas · 7–14 días |
| Inducción Gal4/Gal80ts | cruce a 18 °C → F1 a 18 °C 5 días → **29 °C, 7 días** (cambio de vial cada 2 días) |
| Tratamiento | filtros Whatman con **sacarosa 5 % sola** (control) o **sacarosa 5 % + *P. entomophila* a OD₆₀₀ = 25**, **16 h** antes de disección |
| Réplicas | 2 por celda; 250–500 intestinos y 250 000–750 000 células por réplica |
| Librería | polyA+ (NEB Ultra II Directional), **Illumina HiSeq 2500**, 150 pb paired-end |
| Cuantificación | **salmon 1.10.0** (`--validateMappings --incompatPrior 0.0 --seqBias --gcBias`) sobre el transcriptoma **dm6 r6.31** + consensos de transposones (Senti et al. 2015) |

Diseño: **2 × 2** → A = genotipo (control / aub-RNAi), B = tratamiento (sacarosa / Pe).

Fenotipo publicado: Pe induce proliferación de ISC (PH3); `aub` es **prescindible en
homeostasis** y **necesario para la proliferación inducida por daño**; Aub sube
post-transcripcionalmente por estrés oxidativo (lo bloquea NAC) y actúa vía Myc, Sox21a y eIF3.

---

## 2. Qué se importa

Dos archivos, idénticos salvo **una línea** (la reacción objetivo). Botón **Import** de la app.

| archivo | objetivo | para qué |
|---|---|---|
| `metfluxlive_session_cordero_isc_biomass.json` | `MAR13082` biomasa celular genérica (h⁻¹) | el objetivo estándar; el crecimiento **no** cambia, lo que cambia es el enrutado |
| `metfluxlive_session_cordero_isc_dntp.json` | `MAR09296` demanda de desoxicitidina/dNTP | capacidad de replicación de DNA: **aquí sí aparece la interacción** |

Cada archivo trae, listo y recomputado al importar:

- **4 escenarios guardados**, uno por celda del 2 × 2, con la comparación ya apuntando al
  escenario 1 (homeostasis) y la situación en pantalla = celda 2 (control + Pe).
- **4 tipos celulares propios** construidos desde el RNA-seq (no referencias: van *dentro* del
  archivo, uno por escenario).
- **Medio** `drosHemolymph` (hemolinfa de *Drosophila*), idéntico en las cuatro celdas.
- **Capa RNA-seq diferencial** genome-wide (9 115 genes) con la inferencia de reguladores ya
  ejecutada y `Adf1` marcado en el mapa.
- **La tabla de expresión basal** (`isc_tpm_model_4cells.tsv`, 1 654 genes × 4 columnas) con la que
  se construyeron los cuatro tipos celulares. Va **una sola vez** en el archivo: los escenarios
  guardan sólo el nombre del archivo y su columna, y al importar reutilizan la copia ya cargada
  (`applySettings` en `js/app.js`). Sin esto la app conocía el nombre del archivo pero no su
  contenido, y no podía mostrarlo ni buscar en él. Por eso cada archivo pasó de 278 KB a 340 KB.

Al importar, el navegador pregunta dos cosas: confirmar la carga y avisar de que *«el archivo se
hizo con Fruitfly-GEM 1.7.0; esto es Human-GEM 2.1.1»*. **Acepta**: la app arranca en Human-GEM y
cambia de modelo *después* de la confirmación. Tarda ~10 s (4 escenarios + 4 FBA + ULM).

---

## 3. Cada decisión, y por qué

### 3.1 Tipo celular — construido, no elegido del catálogo

Las TPM por condición (media de las 2 réplicas) se pasan por **el mismo código que usa la app**
(`js/core/ctxbuild.js` + las 57 tareas metabólicas esenciales, `data/tasks/`), con el **corte por
defecto de 1 TPM**. Un gen por debajo se apaga; una reacción sin enzima se bloquea; y se vuelven
a encender los genes necesarios para que ninguna tarea esencial falle (rescate tipo tINIT).
Modo `complex` (AND de ≥5 subunidades se mantiene si ≥80 % están detectadas), el que evita el
artefacto del complejo I.

| celda | genes con TPM | genes apagados | reacciones bloqueadas | genes rescatados | tareas que fallan |
|---|---|---|---|---|---|
| 1 · control · sacarosa | 1654 / 1738 | 406 | **886** | 10 | 0 |
| 2 · control · Pe | 1654 / 1738 | 351 | **736** | 10 | 0 |
| 3 · aub-RNAi · sacarosa | 1654 / 1738 | 286 | **618** | 8 | 0 |
| 4 · aub-RNAi · Pe | 1654 / 1738 | 327 | **694** | 9 | 0 |

Esto ya es un resultado medido: la infección **desbloquea** 150 reacciones en el control
(886 → 736), y las células aub-RNAi parten de un estado menos restringido (618).

### 3.2 Medio de cultivo — la hemolinfa publicada, **sin tocar**

`drosHemolymph` (Wyatt 1961; Tennessen et al., *Methods* 68:105, 2014), 56 componentes.
**No lo he modificado**, y eso es deliberado:

- Las ISC/EB están en la cara **basal** del epitelio, bañadas en hemolinfa. La sacarosa 5 % es un
  tratamiento **luminal**, no el medio de estas células: añadirla al medio sería un error de
  compartimento.
- Las 16 h sin proteína dietética *sí* bajarían los aminoácidos libres de la hemolinfa, pero **no
  encontré ninguna medida publicada en adulto** con dieta sólo-azúcar (busqué; lo único cercano es
  cualitativo y en larva: el cuerpo graso moviliza reservas y la hemolinfa no se vacía). La versión
  anterior de este archivo recortaba todos los aminoácidos ×10 sin fuente. **Eso era inventado y
  está corregido.**
- El medio es **el mismo en las cuatro celdas a propósito**: así toda diferencia entre celdas viene
  del transcriptoma medido, no de un supuesto mío.

Consecuencia honesta: con hemolinfa completa el medio **no** limita el crecimiento
(0,035541 h⁻¹ con y sin tipo celular). El archivo anterior daba 0,02766 h⁻¹ sólo por el recorte
inventado de aminoácidos.

### 3.3 Objetivo — por qué dos archivos

Barrí **los 25 objetivos válidos para mosca** × las 4 celdas (`data/objective_scan.txt`,
`build/scan_objectives.mjs`). Ninguna variante de biomasa separa las celdas; siete objetivos sí,
y **todos con el mismo patrón: el efecto de la infección cambia de signo entre genotipos.**

| objetivo | reacción | 1 ctrl·Suc | 2 ctrl·Pe | 3 aub·Suc | 4 aub·Pe | efecto Pe (ctrl → aub) |
|---|---|---|---|---|---|---|
| biomasa genérica | MAR13082 | 3,554e−2 | 3,554e−2 | 3,554e−2 | 3,554e−2 | 0 % → 0 % |
| **dNTP (desoxicitidina)** | **MAR09296** | **0,2007** | **0,2632** | **0,2729** | **0,2104** | **+31,1 % → −22,9 %** |
| hemo | MAR09107 | 0,1506 | 0,1974 | 0,2047 | 0,1110 | +31 % → −46 % |
| glutamato | MAR09071 | 0,5927 | 0,7802 | 0,8092 | 0,6217 | +32 % → −23 % |
| serina | MAR09069 | 0,5635 | 0,7510 | 0,7800 | 0,5925 | +33 % → −24 % |
| ATP oxidativo | MAR06916 | 17,79 | 18,03 | 18,07 | 16,48 | +1,3 % → −8,8 % |
| escualeno | MAR11842 | 0,2210 | 0,2429 | 0,2458 | 0,2249 | +10 % → −9 % |
| hidroxiprolina | MAR08386 | 0,1875 | 0,7897 | 0,8187 | 0,8187 | +321 % → 0 % |

**dNTP es el que elegí** para el segundo archivo porque es la lectura metabólica directa del
fenotipo publicado: el experimento mide proliferación (PH3) y proliferar es replicar DNA. Y el
resultado es exactamente la frase del paper: la infección sube la capacidad +31 % en control y la
**baja** −23 % cuando falta `aub`. Es decir, `aub` prescindible en homeostasis (0,2007 vs 0,2729) y
necesario bajo daño. Nada de esto se le dijo al modelo: sale del transcriptoma y de la GPR.

Aviso: `MAR09296` está marcado `cellType` en `js/core/objectives.js`, pensado para células
especializadas no proliferantes. Aquí se usa como **lectura de capacidad**, no como la función de
una ISC. El número es un máximo de la red, no un flujo medido.

### 3.4 Capa RNA-seq — la tabla diferencial que va dentro

`data/rna_control_Pe_vs_sucrose.tsv`: **Pe vs sacarosa en moscas control**, el mismo par que la
comparación de FBA en pantalla. Genome-wide (9 115 genes expresados de 13 705), construida con
`studentTP` y `fdr` del propio `js/core/metcontrast.js`.

Al importar: **9 115 genes emparejados, 89 TF evaluados, 25 con q < 0,05.** Top: `Adf1` (z −8,88),
`Spps`, **`Su(H)`** (−7,64), `dl`, `en`, `dsx`. `Su(H)` es el efector de Notch, el regulador maestro
del paso ISC → EB en el intestino de mosca: es el acierto que se puede defender. Coherente con
`esg` bajando en Pe (235/293 → 111/151 TPM) en la tabla de TPM.

La red de mosca es **no firmada** (TFLink + JASPAR): el signo de z es un desplazamiento del regulón,
**no** una dirección de actividad del TF, y por eso la app desactiva las cadenas causales de 3 pasos
y el *knockdown* por FBA. Lo dice ella misma en el diálogo.

---

## 4. El 2 × 2: lo que mide, y lo que no

Además de la tabla emparejada van las **tres tablas de efectos** del diseño factorial, con la
varianza de error **agrupada entre las cuatro celdas** (df = 4 en lugar de df = 2):

| tabla | coeficientes | Σc² | genes q < 0,05 | TF q < 0,05 |
|---|---|---|---|---|
| `rna_control_Pe_vs_sucrose.tsv` (par simple, df = 2) | — | — | **5** | 25 |
| `rna_effect_A_aubRNAi.tsv` | −½ −½ +½ +½ | 1 | **228** | 4 |
| `rna_effect_B_infection.tsv` | −½ +½ −½ +½ | 1 | **968** | 16 |
| `rna_effect_AxB_interaction.tsv` | +1 −1 −1 +1 | **4** | **0** | 3 |

Dos resultados que se leen solos:

1. **5 → 968.** Con el mismo dato, el contraste por pares con n = 2 detecta 5 genes y el efecto
   principal del 2 × 2 detecta 968. Toda la diferencia es el df: 2 frente a 4. Esto es el argumento
   para soportar diseños 2 × 2 en la herramienta, medido sobre datos reales.
2. **La interacción sigue en 0.** Su SE es exactamente el doble (√(4/1)), así que necesita 4× el
   tamaño de efecto. Ni con 9 115 pruebas sale una sola a q < 0,05. Confirma, ahora en RNA
   genome-wide, lo que ya salía en la metabolómica.

Cómo cargarlas: *Interpret → Expression profiles (RNA-seq)*, pegar o subir el `.tsv`, **Run**.
Sustituye la capa sin tocar nada más.

Dos trampas que encontré y arreglé al construirlas, por si se replican:

- **Suelo de detección, no moderación de varianza.** Sin filtrar por expresión, el primer gen por q
  en ambas tablas era basura: `DIP-iota` (log2FC −0,24, q 1,8e−4) y `CG13361` (+0,13), genes a ~0 TPM
  cuyas réplicas coinciden por azar y hacen explotar la t. Exigir **≥ 1 TPM en al menos una celda**
  (13 705 → 9 115 genes) lo resuelve. Un offset s0 tipo SAM **no** sirve aquí: a partir de 0,12 log2
  borra toda la significancia (la rejilla está en `build/diff.mjs --grid`). Se usa s0 = SE mínima del
  panel, nada más.
- **Sin columna `stat` en la tabla por pares.** Con n = 2 contra n = 2 la varianza dentro de grupo es
  **exactamente cero en 294 de los 9 115 genes** (t = ∞), el |t| finito máximo es **1277** y 152 genes
  pasan de 20, con una mediana de 1,41. Un vector así no sirve de estadístico para el ULM, así que la
  tabla lleva sólo `log2FC` y `padj` y el ULM usa el log2FC, que está acotado. Las tres tablas de
  efectos sí llevan `stat`, porque con la varianza agrupada (df = 4) el máximo baja a 32,8 (efecto B).

---

## 5. Trampa en los datos: `aub` parece SUBIR en el knockdown

| gen | ctrl·Suc | ctrl·Pe | aub·Suc | aub·Pe |
|---|---|---|---|---|
| `aub` | 0,02 / 0,28 | 0,32 / 0,35 | **13,3 / 10,3** | **14,0 / 20,8** |
| `upd3` (daño, JAK/STAT) | 51,5 / 71,2 | **217,7 / 202,3** | 154,8 / 246,6 | 433,3 / 406,5 |
| `esg` (progenitor) | 234,9 / 292,9 | 111,1 / 150,9 | 353,6 / 299,4 | 159,8 / 194,0 |
| `Tret1-2` (transportador de trehalosa) | 8,1 / 16,3 | **0,13 / 0,40** | 15,6 / 11,9 | 6,8 / 2,9 |
| `Sod1` | 268 / 325 | 486 / 617 | 284 / 313 | 274 / 285 |

`aub` sale **60× más alto** en las muestras aub-RNAi (media 14,60 frente a 0,244 TPM). No es un error de la tabla: VDRC #106999 es una
línea KK, y el transcrito del hairpin UAS **contiene secuencia de `aub`**, así que salmon le asigna
esas lecturas. Quien mire `aub` en esta tabla concluirá lo contrario del experimento. Es un artefacto
conocido de cuantificar líneas de RNAi.

Lo que sí valida que todo está bien montado: `upd3` ×3,5 con Pe, `esg` a la mitad, `Sod1` arriba
(estrés oxidativo), `Tret1-2` colapsando a 0,1–0,4 TPM. Y `aub` casi ausente en control
(0,02–0,35 TPM) incluso con Pe, que es justo lo que dice el paper: la subida de Aub es
**post-transcripcional**.

---

## 6. Límites de este montaje

1. **El crecimiento no distingue las celdas.** Con hemolinfa completa, `MAR13082` da 0,035541 h⁻¹ en
   las cuatro y también sin tipo celular: ninguna reacción bloqueada es limitante. Lo que cambia es
   el **enrutado**: entre celda 1 y celda 2, **201 reacciones cambian de flujo y 116 se encienden o
   apagan** (pFBA; pares completos en `verification.json`). Si se quiere un número que se mueva, el
   archivo dNTP.
2. **No hay flujos de intercambio medidos** para ISC de mosca, así que `measured = none`. Sin ellos
   el FBA sólo da capacidades máximas, no flujos.
3. **No hay metabolómica.** GSE253624 es RNA-seq. Las capas de metabolómica intracelular,
   exometabolómica y proteómica quedan vacías — y con ellas la clasificación
   transcripcional vs post-transcripcional de cuellos de botella, que la app pide explícitamente.
4. **La auxotrofía de esteroles no está representada.** `MAR01715` (escualeno sintasa) y `MAR01498`
   (lanosterol sintasa) no tienen GPR en Fruitfly-GEM, así que ni el medio ni el corte de TPM pueden
   apagarlas. La mosca es auxótrofa de esterol; el modelo no lo sabe.
5. **El colapso de `Tret1-2` es invisible al modelo.** No porque falte GPR en el transporte de
   trehalosa (`MAR10481` no tiene GPR, cierto), sino porque donde `Tret1-2` aparece
   (`MAR04321`, `MAR04858`, `MAR05029`) va en un `or` con `sut1`, `sut2`, `sut3`, `Glut1`, `CG7882`.
   Una sola isoforma cayendo no bloquea nada.
6. **Termodinámica a 298,15 K**, y las moscas estaban a **29 °C (302,15 K)**. `data/fruitfly-gem/thermo.json`
   trae `cond.T = 298.15`; los ΔG′ son del modelo, no de este experimento. (Hay un hilo abierto para
   construir tablas a varias temperaturas.)
7. **El mecanismo del paper es traduccional** (eIF3, Myc, Sox21a). Un GEM no tiene traducción: todo
   lo que se ve aquí pasa por el mRNA, que es precisamente la capa donde el paper dice que `aub`
   **no** actúa.
8. **`aub` no está en Fruitfly-GEM** (no es un gen metabólico). El knockdown no se representa como
   perturbación de gen: entra sólo por el transcriptoma de las células aub-RNAi. `perturbations` va
   vacío a propósito.
9. **El RNA-seq es polyA+ de células clasificadas por FACS**, 2 réplicas. La disociación con elastasa
   y el sorting alteran el metabolismo; el transcriptoma es de células ya fuera del tejido.
10. **Red regulatoria no firmada** (ver 3.4). Los z no son direcciones.
11. **GEO no da la duración del tratamiento ni la temperatura**; ambas salen del texto del artículo
    (16 h, 29 °C). GEO dice sólo *«standard conditions at room temperature»* para la cría.
12. **FBtr retirados.** 234 de 29 918 transcritos por muestra no mapean a gen (0,27 % de la TPM):
    son los consensos de transposones (`copia` 913 TPM, `roo`, `Doc`, `Dm88`) más 5 FBtr de r6.31 que
    ya no existen en la anotación actual. Los transposones son el objeto del paper original, pero no
    son genes metabólicos.

---

## 7. Licencias y procedencia

| dato | fuente | licencia |
|---|---|---|
| TPM (8 muestras) | GEO GSE253624 `*_quant.sf.gz` | datos de fuente abierta en GEO; artículo CC BY (Cell Reports) |
| datos fuente del artículo | [doi:10.5525/gla.researchdata.2169](https://doi.org/10.5525/gla.researchdata.2169) | CC BY 4.0 |
| FBtr → FBgn → símbolo | Ensembl 115, `Drosophila_melanogaster.BDGP6.54.115.gtf.gz` (FlyBase) | Ensembl: libre; FlyBase: CC BY 4.0 |
| medio hemolinfa | Wyatt 1961; Tennessen et al. *Methods* 68:105 (2014) | — (recetas publicadas) |
| regulones de mosca | TFLink v1.0 + JASPAR 2024 (`data/fruitfly-gem/regulons.json`) | TFLink no comercial; JASPAR CC BY 4.0 |
| tareas metabólicas | Human-GEM 2.1.1 `metabolicTasks_Essential.txt` | CC BY 4.0 |

## 8. Reconstruirlo desde cero

```bash
# 1. los 8 quant.sf de GEO (en su propio directorio vacío)
for g in 8024327:esg-Gal4_ISCs-EBs_Sucrose_polyA_rep1 ... ; do
  curl -o GSM${g%%:*}.quant.sf.gz \
    "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8024nnn/GSM${g%%:*}/suppl/GSM${g%%:*}_${g##*:}_quant.sf.gz"
done
# metadatos: ...geo/query/acc.cgi?acc=GSE253624&targ=gsm&form=text&view=brief

# 2. el GTF de Ensembl (FBtr -> símbolo FlyBase)
curl -O https://ftp.ensembl.org/pub/release-115/gtf/drosophila_melanogaster/Drosophila_melanogaster.BDGP6.54.115.gtf.gz

# 3. tablas de expresión            -> data/isc_tpm_*.tsv
python3 -I build/expr.py <gtf.gz> <quantdir> ../../data/fruitfly-gem/model.json <tx2gene.json> out/
# 4. tablas diferenciales           -> data/rna_*.tsv   (añadir --grid para la calibración de s0)
node build/diff.mjs out/isc_tpm_genomewide_8samples.tsv out/diff --s0q 0 --minTpm 1
# 5. los 4 tipos celulares          -> data/contexts.json   (~3,5 min; el primero ~165 s)
node build/contexts.mjs out/isc_tpm_model_4cells.tsv out/contexts.json
# 6. las 2 sesiones + verificación   (corre el Simulator real)
node build/session.mjs out/contexts.json out/diff out/final
# 7. comprobaciones
node build/validate.mjs out/final/*.json                      # 100 % estructural, sin navegador
cd ../.. && python3 -m http.server 8099 --bind 127.0.0.1 &     # y luego, en otra terminal:
PLAYWRIGHT_BROWSERS_PATH=~/.cache/ms-playwright node build/browser.mjs <session.json> shot.png
# 8. barrido de objetivos           -> data/objective_scan.txt (~7 min)
node build/scan_objectives.mjs out/contexts.json drosHemolymph
```

`build/expr.py` necesita `tx2gene.json` sólo como respaldo para FBtr retirados; sin él pierde
5 transcritos. Playwright: `npm install playwright@1.49.1` (Node 18 rechaza versiones más nuevas);
el binario de Firefox está en `~/.cache/ms-playwright/firefox-1466`.

## 9. Verificación realizada

- `build/validate.mjs`: **todas las comprobaciones pasan** en los dos archivos — 56 componentes de
  medio resuelven, el medio es el preset `drosHemolymph` sin modificar, el objetivo existe y está en
  la lista interna, los 4 tipos celulares traen sus genes apagados con símbolos conocidos, 0 tareas
  esenciales fallan, 4 nombres de escenario distintos, `compare_with` apunta a uno de ellos,
  9 115 genes se parsean sin avisos, y `js/core/session.js` resume el archivo.
- `build/session.mjs`: los 4 escenarios de cada archivo resueltos con el **Simulator real**
  (`js/sim.js` + HiGHS), estado `optimal` en los 8 casos.
- `build/browser.mjs`: **importados en Firefox headless sobre la app real**, sin un solo error de
  consola. Estado final: *«Steady state · optimal · 8,5 s Session imported (4 scenario(s))»*;
  los cuatro escenarios aparecen en la lista con 0,201 / 0,263 / 0,273 / 0,210 (dNTP) y
  0,0355 ×4 (biomasa); el tipo celular, el medio, la capa `rna` y `Adf1` marcado, correctos.

## 10. Contenido de la carpeta

```
metfluxlive_session_cordero_isc_biomass.json   importar esto (objetivo = biomasa)
metfluxlive_session_cordero_isc_dntp.json      importar esto (objetivo = dNTP)
verification.json                              números medidos de los 2 archivos
data/   isc_tpm_genomewide_8samples.tsv        13 705 genes × 8 muestras
        isc_tpm_model_8samples.tsv             1 654 genes del GEM × 8 muestras
        isc_tpm_model_4cells.tsv               1 654 genes × 4 celdas (entrada de los tipos celulares)
        rna_control_Pe_vs_sucrose.tsv          la capa que va dentro de la sesión
        rna_effect_{A_aubRNAi,B_infection,AxB_interaction}.tsv
        contexts.json  expr_stats.json  diff_stats.json  objective_scan.txt
build/  expr.py diff.mjs contexts.mjs session.mjs validate.mjs browser.mjs scan_objectives.mjs
geo/    GSE253624_series.txt  GSE253624_samples.txt   (metadatos literales de GEO)
superseded/  la versión del 7 dic 2026, intacta
```
