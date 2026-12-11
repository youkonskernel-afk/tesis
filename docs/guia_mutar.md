# Reparar las mutaciones viejas de `tests/mutar.py`

Esta guía es para que lo hagas tú, en tu Mac. Cubre cuatro pasos: diagnosticar las dos mutaciones
`[VIEJA]` del etiquetado y el `[HUECO]` que depende de `pysam`, apuntarlas de nuevo al código que
corresponde, verificar que detectan lo que dicen y subir el cambio. Todo está medido sobre `8ef848d`
(`claude/confident-tesla-uin6db`) el 2026-12-11.

---

## 0. Dónde estás

La corrida completa de `mutar.py` en la sesión cloud, sin `pysam` ni ViennaRNA, dio
**261 mutaciones: 258 detectadas, 1 hueco y 2 patrones viejos.**

| veredicto | mutación | causa | qué hacer |
| :-- | :-- | :-- | :-- |
| `[VIEJA ]` | `matriz: el etiquetado ignora la holgura de 3'` | la línea que muta desapareció en `aa9a0cf` | apuntarla al código actual (§3) |
| `[VIEJA ]` | `matriz: el etiquetado ignora los mismatches` | ídem | apuntarla al código actual (§3) |
| `[HUECO ]` | `control: el recorte del BAM ignora el tope` | el chequeo que la detecta se saltea sin `pysam` | nada en el código: correrla en `srna2` (§2.3) |

Te toca editar dos tuplas de `tests/mutar.py`, verificar y subir. Opcionalmente puedes cubrir el
hueco de la réplica (§4), que no aparece en la salida de `mutar.py`. Sin la réplica son 30-60 min
de trabajo, más lo que tarde `mutar.py` completo en tu Mac.

---

## 1. Cómo funciona `mutar.py` y qué no muestra su salida

### 1.1 Una mutación

```python
("matriz: el etiquetado ignora los mismatches",   # nombre: el bug que simula
 "scripts/matriz.py",                              # fichero, relativo a la raíz
 [("<texto exacto de hoy>", "<texto roto>")]),     # uno o más pares (viejo, nuevo)
```

Una mutación con varios pares rompe varios sitios a la vez. Sirve cuando dos rutas del código se
cubren entre sí y romper una sola no cambiaría nada (ver `sralite: ni candidatos ni find`).

### 1.2 El ciclo

1. Copia el repo entero a un directorio temporal, sin `.git` ni `__pycache__`. Copia tu **working
   tree**, no el último commit: lo que tengas sin commitear entra, así que no hace falta commitear
   para probar.
2. **Línea de base.** Corre `./tests/run_all.sh` sobre la copia sin mutar. Si da alguna falla, se
   niega a seguir (`[ERROR ]`, sale con 2), porque con fallas de base cualquier mutación saldría
   detectada.
3. Para cada mutación cuyo nombre contenga el filtro:
   - restaura `scripts/` y `notebooks/` desde tu working tree;
   - si algún `viejo` no está en el fichero, marca `[VIEJA ]` y pasa a la siguiente;
   - si están todos, reemplaza la **primera** aparición de cada uno (`str.replace(viejo, nuevo, 1)`),
     corre `run_all.sh` y lee cuántas fallas hubo en el resumen.
4. Veredicto:
   - `[OK    ]` con al menos una falla;
   - `[HUECO ]` con cero;
   - `[ERROR ]` si `run_all.sh` no imprimió resumen (cuenta como hueco).

   Sale con 1 si hubo huecos o viejas, y con 0 si no.

El filtro es una parte del nombre y no distingue mayúsculas: `./tests/mutar.py "etiquetado ignora"`.

### 1.3 Seis cosas que la salida no muestra

1. **Solo se restauran `scripts/` y `notebooks/`.** Una mutación sobre `tests/` o `data/` no se
   deshace y contamina todas las que vienen después. Las 261 de hoy están en esos dos árboles, y
   una nueva tiene que estarlo también.
2. **`replace(..., 1)` cambia solo la primera aparición y no avisa si hay más.** El chequeo de
   `[VIEJA ]` mira que el patrón exista, no que sea único. Un patrón repetido puede romper otra
   función y salir `[OK]` o `[HUECO]` por razones que no tienen que ver con el nombre.
3. **Una mutación que rompe la sintaxis sale `[OK]`.** El banco se cae con un traceback y no
   imprime ningún `MAL`. `run_all.sh` cuenta como una falla a un banco que sale con código distinto
   de 0 sin `MAL`. Hace bien, porque si no, un banco caído se leería como verde. Pero el resultado
   es `[OK] -> 1 chequeo(s) en rojo`, igual que cuando un chequeo detecta la mutación de verdad
   (medido en §3.6).
4. **"N chequeo(s) en rojo" no dice cuáles.** `mutar.py` solo guarda el número. Para saber si se
   puso rojo el chequeo que corresponde, hay que reproducir la mutación a mano (§3.5).
5. **Un hueco puede depender de la máquina.** Los chequeos que necesitan `pysam`, ViennaRNA o
   `YASMA_PYTHON` se saltean donde no están. Según `CLAUDE.md`, `run_all.sh` da 1242 chequeos sin
   ninguno, 1253 en `srna2` y 1256 con `YASMA_PYTHON`. Una mutación que solo esos chequeos detectan
   sale `[HUECO]` en una máquina y `[OK]` en otra.
6. **El docstring habla de `PATRON NO ENCONTRADO`, pero la salida imprime `[VIEJA ]`.** Son lo
   mismo.

---

## 2. Diagnóstico: compruébalo tú antes de tocar nada

Todo se corre en la raíz del repo, con `srna2` activado (`micromamba activate srna2`; ver
`docs/guia_local.md`). Ese entorno trae bash 5, las herramientas GNU, `pysam` y ViennaRNA.

### 2.1 Reproduce las dos viejas

```bash
./tests/mutar.py "etiquetado ignora"
```

Tarda lo mismo que la línea de base, unos 40 s en la sesión cloud: con las viejas no se corre
ningún banco. Salida esperada:

```
[VIEJA ] matriz: el etiquetado ignora la holgura de 3'
          el patron ya no esta en scripts/matriz.py: y=int(mm <= max_mm and abs(dlen) <= holgura)
[VIEJA ] matriz: el etiquetado ignora los mismatches
          el patron ya no esta en scripts/matriz.py: y=int(mm <= max_mm and abs(dlen) <= holgura)

2 mutaciones: 0 detectadas, 0 huecos, 2 patrones viejos
```

### 2.2 Encuentra dónde quedó la línea

`git log -S` lista los commits que cambian cuántas veces aparece un texto:

```bash
git log -S 'y=int(mm <= max_mm and abs(dlen) <= holgura)' --oneline -- scripts/matriz.py
```

```
aa9a0cf matriz.py replica: ¿el locus del primario reaparece en el duplicado?
ebdbce2 Matriz de features por locus: scripts/matriz.py y notebooks/30_matriz
```

`ebdbce2` creó esa línea y `aa9a0cf` la sacó. Para ver qué puso en su lugar:

```bash
git show aa9a0cf -- scripts/matriz.py
```

Vas a ver que la condición pasó a una función nueva, `califica(m, max_mm, holgura)`, y que
`etiquetar` ahora la llama. También vas a ver que `mejor_coincidencia` ganó una variable `pasa`,
para preferir el maduro que pasa los umbrales. Si corres el mismo `git log -S` sobre
`tests/mutar.py`, solo aparece `ebdbce2`. `aa9a0cf` agregó mutaciones para la réplica y para
`pasa`, pero no actualizó estas dos. Desde entonces, nada comprueba que los bancos se quejen si el
etiquetado deja de aplicar un umbral.

### 2.3 El hueco que depende de `pysam`

```bash
python3 -c "import pysam; print(pysam.__version__)"
```

```bash
./tests/mutar.py "recorte del BAM"
```

En `srna2` deberías ver
`[OK    ] control: el recorte del BAM ignora el tope  -> 1 chequeo(s) en rojo`. En la sesión cloud
lo medí sin y con `pysam` (0.24.1): sin él salió `[HUECO]` y con él, `[OK]`. El chequeo que la
detecta está en `tests/test_tradeoff_parche.py`, y cuando no hay `pysam` ese banco imprime
`(salteado el recorte: sin pysam)`.

No hay nada que arreglar en el código. Tampoco conviene "cerrar" el hueco sacando el salteo: en una
máquina sin `pysam`, el banco se caería.

Si en `srna2` igual sale `[HUECO]`, entonces sí es un hueco. Corre
`python3 tests/test_tradeoff_parche.py` y mira si el chequeo del recorte corre o se saltea.

---

## 3. Reparar las dos viejas

### 3.1 Lee el código que vas a mutar

`scripts/matriz.py`, desde la línea 611 más o menos:

| función | qué hace en el criterio |
| :-- | :-- |
| `mejor_coincidencia(seq, indice, semilla, max_mm, holgura)` | **elige** el maduro. Entre los que comparten la semilla, prefiere primero los que pasan los umbrales (`pasa`), después los que tienen menos diferencias y después los de largo más parecido |
| `califica(m, max_mm, holgura)` | **decide** si la coincidencia elegida pasa los dos umbrales |
| `etiquetar(...)` | llama a las dos; `y` es lo que devuelve `califica` |
| `replica(...)` | llama a las dos, dos veces: para la réplica en el mismo lugar (`rep_lugar`) y para la réplica por secuencia en todo el duplicado (`rep_secuencia`) |

Constantes: `SEMILLA = 8`, `MAX_MM = 1`, `HOLGURA = 3`.

Las dos mutaciones viejas simulaban un bug en la **decisión** ("el etiquetado ignora X"). La
elección ya tiene su propia mutación, sobre `pasa`:
`etiquetar: vuelve a ganar el más parecido aunque no califique`.

### 3.2 Decisión D1: dónde mutar

Para cada variante corrí `tests/test_matriz.py` sobre una copia mutada y anoté qué chequeos se
pusieron rojos:

| variante | qué rompe | chequeos en rojo |
| :-- | :-- | :-- |
| A. dentro de `califica()`, sin la condición de holgura | etiquetar **y** réplica | 2: §7 `+4 nt en 3': NO, pero queda la referencia` y §7b `si ninguno califica, igual informa el más parecido` |
| B. dentro de `califica()`, sin la condición de diferencias | etiquetar y réplica | 1: §7 `2 diferencias: NO, mm=2` |
| C1. en la llamada de `etiquetar`, pasándole una holgura enorme | solo etiquetar | 2: los mismos que A |
| C2. en la llamada de `etiquetar`, pasándole un máximo de diferencias enorme | solo etiquetar | 1: el mismo que B |
| D. en cualquiera de las dos llamadas de `replica` | solo réplica | **0** (ver §4) |

Lo que ganas y lo que pierdes con cada una:

- **A/B, dentro de `califica`.** Rompes el criterio donde vive, que es justamente donde lo puso
  `aa9a0cf`. Si algún día `etiquetar` deja de usar `califica`, la mutación sale `[HUECO]` y te
  enteras. La contra es que rompe también la réplica, y como la réplica no tiene chequeos de
  umbral (D da 0), todo lo que se detecta viene del etiquetado.
- **C1/C2, en la llamada.** Aíslas el etiquetado y el nombre de la mutación queda exacto. Pero el
  patrón tiene que incluir `y=int(` para ser único (§3.3), y pasar un umbral gigante simula
  "alguien cambió el argumento", que es otro bug que "alguien borró la condición".
- **Las dos.** Son cuatro mutaciones en vez de dos, y cada una suma unos 40 s a la corrida
  completa.

Recomendación: A/B, para romper el criterio donde vive. Si quieres cubrir la réplica (y deberías,
§4), hazlo con mutaciones aparte.

### 3.3 Requisitos del patrón

- **Exacto.** Espacios, sangría y comillas idénticos al fichero. Cópialo del fichero, no del diff
  ni de esta guía.
- **Único.** Compruébalo antes de guardar la mutación:

  ```bash
  grep -cF -- 'el texto de tu patrón' scripts/matriz.py
  ```

  Tiene que dar `1`. El `--` va siempre, porque si el patrón empieza con `-`, grep lo toma como
  una opción (es una de las trampas de `CLAUDE.md`). Si el patrón tiene un salto de línea (`\n`),
  grep no sirve; usa Python:
  `python3 -c "import pathlib; print(pathlib.Path('scripts/matriz.py').read_text().count('...'))"`.

  Ejemplo medido: `califica(m, max_mm, holgura)` aparece **2** veces, en `etiquetar` y en
  `replica`. Usado como patrón, rompería solo la primera, la de `etiquetar`, sin avisar que hay
  otra.
- **Mínimo.** Haz el cambio más chico que produzca el bug que dice el nombre. Mientras más
  toques, más fácil que se ponga rojo un chequeo por otra razón.
- **Que cambie el comportamiento.** Si el cambio no altera lo que hace el programa (por ejemplo,
  invertir el orden de los dos `and`), es un mutante equivalente: siempre sale `[HUECO]` sin que
  falte ningún chequeo.
- **Que compile** (§3.6).
- **En `scripts/` o `notebooks/`** (§1.3, punto 1).

### 3.4 Edita las dos tuplas

Están en `tests/mutar.py`, desde la línea 489 más o menos. En cada una:

- `viejo` es la línea de `califica`, o la de la llamada si elegiste C, copiada tal cual;
- `nuevo` es esa misma línea sin la condición que el nombre dice que se ignora: la holgura en una,
  las diferencias en la otra.

**Decisión D2: ¿mantener los nombres o cambiarlos?**

- Mantenerlos: el filtro que ya usas sigue funcionando, `git log -S` sigue el historial y el
  nombre describe lo que el banco detecta, porque solo se ponen rojos §7 y §7b.
- Cambiarlos (por ejemplo, a "matriz: califica ignora la holgura de 3'"): describe mejor el
  código que rompe si elegiste A/B, porque rompe también la réplica.

Recomendación: mantenerlos y explicar la diferencia en el comentario.

Encima de las dos tuplas, agrega un comentario de una o dos líneas que diga por qué apuntan ahí y
desde qué commit. Así, el próximo que vea una `[VIEJA]` sabe qué refactor buscar.

### 3.5 Verifica que detectan lo que dicen

Primero con `mutar.py`:

```bash
./tests/mutar.py "etiquetado ignora"
```

Lo que tiene que salir si elegiste A/B (o C1/C2):

```
[OK    ] matriz: el etiquetado ignora la holgura de 3'  -> 2 chequeo(s) en rojo
[OK    ] matriz: el etiquetado ignora los mismatches  -> 1 chequeo(s) en rojo

2 mutaciones: 2 detectadas, 0 huecos, 0 patrones viejos
```

En la sesión cloud tardó unos 2 min.

Después confirma **cuáles** se pusieron rojos (§1.3, punto 4). Para cada mutación, aplica el
cambio a mano en `scripts/matriz.py`, corre solo el banco (tarda menos de un segundo) y deshaz el
cambio:

```bash
PYTHONDONTWRITEBYTECODE=1 python3 tests/test_matriz.py | grep MAL
```

```bash
git restore scripts/matriz.py
```

```bash
git status --short
```

Tienen que aparecer los chequeos de la tabla de §3.2, y entre corchetes el valor que vio cada uno:
por ejemplo, `'y': 1` donde esperaba 0. Si en vez de `MAL` sale un `Traceback`, el `nuevo` rompió
la sintaxis y el `[OK]` era falso. Al final, `git status --short` no debe mostrar
`scripts/matriz.py`.

No corras `mutar.py` con un cambio manual todavía puesto: la línea de base fallaría y se negaría a
seguir. En ese caso, que se niegue es lo correcto.

### 3.6 Dos trampas que medí al escribir esta guía

- **Una línea rota sale `[OK]`.** Dejé la línea de `califica` cortada a media expresión.
  `test_matriz.py` se cayó con `SyntaxError`, cero `MAL` y código 1, y `run_all.sh` imprimió
  `[MAL] test_matriz.py 0 ok, 1 fallas (rc=1)`. Con eso, `mutar.py` habría dicho
  `[OK] -> 1 chequeo(s) en rojo`, lo mismo que con la variante B. La pista es que el total de
  chequeos de `run_all.sh` bajó de 1246 a 1091, porque los 156 de `test_matriz.py` no llegaron a
  correr. Pero `mutar.py` no muestra ese total. Por eso el paso manual de §3.5 no es opcional.
- **Un `.pyc` viejo puede correr en lugar de tu mutación.** Python decide si usar el bytecode
  cacheado comparando el tamaño del fuente y su fecha de modificación **en segundos**. Probando
  variantes en un loop, dos mutaciones del mismo tamaño quedaron escritas en el mismo segundo, y
  la segunda corrió el código de la primera. El patrón ambiguo de §3.3 dio 0 `MAL` con caché y 2
  sin caché. A `mutar.py` no le pasa, porque borra y vuelve a copiar `scripts/` antes de cada
  mutación. Pero si pruebas variantes a mano o con un script, usa `PYTHONDONTWRITEBYTECODE=1` (o
  `python3 -B`), o borra `scripts/__pycache__`.

---

## 4. Decisión D3: la réplica no tiene cobertura de umbrales

Lo medí con la variante D de §3.2, en las cuatro combinaciones: quitar la holgura o el máximo de
diferencias, en la llamada que decide `rep_lugar` o en la que decide `rep_secuencia`. En ninguna
se puso rojo **ningún** chequeo. `mutar.py` no lo reporta porque no existe una mutación que lo pruebe. Es un hueco real, y
está en la parte del diseño que valida los candidatos: si un cambio aflojara el criterio, la tasa
de réplica subiría sin que nada fallara. No significa que la réplica esté mal hoy, sino que nada te
avisaría si cambia.

La causa está en §10 de `tests/test_matriz.py`. Ahí, todos los loci del duplicado tienen como RNA
mayoritario `MIR` u `OTRO`, sin cambios. Las variantes están del lado del primario, y son dos: un
isomiR con 2 nt de más en 3', que pasa la holgura, y uno con el 5' corrido, que no comparte la
semilla. No hay ningún par que comparta la semilla y **no** pase un umbral.

Si decides cubrirlo, hazlo en este orden. Es el que usa el proyecto para no escribir chequeos que
no prueban nada:

1. **Agrega las mutaciones** en `tests/mutar.py`: una por umbral, o una por llamada, en `replica`.
   El patrón tiene que ser único. Las dos líneas de `replica` que llaman a `califica` se
   distinguen por lo que las rodea: `g = por_id[...]` en una y `"rep_secuencia":` en la otra.
2. **Córrelas y confirma que salen `[HUECO]`.** Si sale `[OK]`, algo cambió desde que medí esto:
   averigua qué antes de seguir.
3. **Escribe el chequeo en §10.** Necesitas un locus del primario que se solape con uno del
   duplicado cuyo mayoritario comparta la semilla pero no pase un umbral: 4 nt de más, o 2
   diferencias después de la semilla. Comprueba los valores que usa el programa:
   `rep_lugar == 0` y `rep_locus == ""`.

   Cuidado con `rep_secuencia`: busca en **todo** el duplicado, y el fixture está lleno de `MIR`
   exactos. Si pones la variante en el duplicado y `MIR` en el primario, `rep_lugar` da 0, pero
   `rep_secuencia` da 1 por culpa de los otros `MIR`. Tienes tres salidas: elegir secuencias que no
   coincidan con ningún otro locus, comprobar solo `rep_lugar`, o armar un `dup` aparte para este
   caso.
4. **Corre el banco sin mutar.** El chequeo nuevo tiene que pasar.
5. **Corre las mutaciones nuevas.** Ahora tienen que salir `[OK]`. Con §3.5 confirmas que el que
   se puso rojo es el chequeo nuevo.

Lo que cuesta: uno o dos casos en §10 y dos mutaciones, alrededor de una hora. Lo que ganas: queda
cubierto el criterio que sostiene la validación independiente.

---

## 5. Antes de subir

Las cuatro verificaciones de `CLAUDE.md`, en tu Mac y con `srna2` activado:

```bash
./tests/run_all.sh
```

```bash
./scripts/check_docs.py
```

```bash
./scripts/validate_notebooks.py
```

```bash
caffeinate -is ./tests/mutar.py 2>&1 | tee ~/mutar_completo.log
```

Lo que tiene que salir:

- `run_all.sh`: 0 fallas, con 1253 chequeos en `srna2` (más los que hayas agregado en §4).
- `check_docs.py`: `los docs coinciden con data/`.
- `validate_notebooks.py`: `0 con problemas`.
- `mutar.py`: **261 mutaciones (más las que hayas agregado), todas detectadas, 0 huecos y 0
  patrones viejos**.

`mutar.py` completo es lento. En la sesión cloud, con 4 núcleos, tomó unos 41 s por mutación:
unas 3 h en serie. En tu Mac no está medido. `caffeinate -is` impide que el Mac se duerma mientras
corre (ver §2.4 de `docs/guia_local.md`), y el log queda en tu carpeta de usuario, fuera del repo.

**Si quieres paralelizarlo.** `mutar.py` no trae opción para eso, pero se puede hacer desde
afuera:

- un script que importe `tests/mutar.py` como módulo (con `importlib`), reemplace `MUTACIONES` por
  `MUTACIONES[k::n]` y llame a su `main()`;
- lanzarlo `n` veces, con `k = 0…n-1`, cada una a su propio log.

Es seguro, porque cada proceso arma su propia copia temporal y los bancos usan `mktemp`. Cada
tanda corre su propia línea de base. Como el trabajo es todo CPU, conviene que `n` no supere los
núcleos físicos (`sysctl -n hw.physicalcpu`). En la sesión cloud, 4 tandas tardaron 47 min. Ese
script no va al repo.

Antes de commitear:

```bash
git diff --stat
```

Solo tiene que aparecer `tests/mutar.py`, más `tests/test_matriz.py` si hiciste §4. Si aparece
`scripts/matriz.py`, te quedó puesta una mutación de §3.5.

---

## 6. Commit y push

Sigue el circuito de §4.1 de `docs/guia_local.md` (rama propia, credenciales). Un buen punto de
partida es `claude/confident-tesla-uin6db`, que ya tiene esta guía y la de R:

```bash
git fetch origin
```

```bash
git switch claude/confident-tesla-uin6db
```

```bash
git switch -c arreglo-mutar
```

Para el mensaje, sigue el estilo del repo. La primera línea empieza con `mutar.py:` y dice qué
cambió. El cuerpo explica por qué (`aa9a0cf` movió la condición a `califica`), a dónde apuntan
ahora y cómo lo verificaste: cuántos chequeos se pusieron rojos y cuáles. En zsh, si el mensaje
lleva `!`, va entre comillas simples.

```bash
git add tests/mutar.py
```

```bash
git commit
```

```bash
git push -u origin arreglo-mutar
```

---

## 7. Para que no vuelva a pasar (opcional)

La causa de fondo es que `aa9a0cf` reorganizó código cubierto por mutaciones y nada le avisó.
`mutar.py` completo tarda horas y es fácil saltárselo. Tres medidas, de la más barata a la más
cara:

| medida | qué atrapa | cuánto cuesta |
| :-- | :-- | :-- |
| **Un modo rápido de `mutar.py` que solo revise los patrones**: que cada `viejo` aparezca **exactamente una** vez, sin copiar el repo ni correr bancos | las `[VIEJA]` y los patrones ambiguos (§1.3, punto 2), en un segundo y en cada commit | 15-20 líneas; hay que decidir si va dentro de `run_all.sh` o aparte |
| **Una regla en `CLAUDE.md`**: cuando muevas código que alguna mutación cubre, corre `mutar.py` con el filtro de esa área en el mismo commit | el caso de `aa9a0cf` | una línea, pero depende de que alguien se acuerde |
| **Que `mutar.py` diga qué chequeos se pusieron rojos**, no solo cuántos | los `[OK]` falsos por sintaxis (§3.6) y los rojos por otra causa | leer los `MAL` de la salida de `run_all.sh` y guardarlos; más salida que revisar |

La primera es la que más rinde: un error que hoy tarda horas en aparecer se vuelve visible al
instante.

---

## 8. Resumen

| | decisión | opciones | recomendación |
| :-- | :-- | :-- | :-- |
| D1 | dónde mutar | `califica` / la llamada de `etiquetar` / las dos | `califica` |
| D2 | nombres | mantenerlos / cambiarlos | mantenerlos, con un comentario |
| D3 | réplica | cubrirla ahora / dejarla anotada | cubrirla: es el criterio de validación |
| D4 | prevención | modo rápido / regla / salida detallada | modo rápido |

Lista de verificación:

- [ ] §2: reproduje las dos `[VIEJA]` y encontré `aa9a0cf` con `git log -S`.
- [ ] §2.3: en `srna2`, `recorte del BAM` sale `[OK]`.
- [ ] §3.3: cada patrón nuevo aparece exactamente una vez.
- [ ] §3.5: `mutar.py "etiquetado ignora"` da 2 detectadas, y a mano vi los `MAL` esperados (sin
  `Traceback`).
- [ ] §4 (si aplica): las mutaciones nuevas salieron `[HUECO]` antes del chequeo y `[OK]` después.
- [ ] §5: las cuatro verificaciones dieron verde, y `git diff --stat` muestra solo lo que toqué.
- [ ] §6: hice el commit explicando el porqué, y el push.
