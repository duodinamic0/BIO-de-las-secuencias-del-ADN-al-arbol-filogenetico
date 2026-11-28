# Reconstrucción filogenética: de las secuencias de ADN al árbol filogenético

Repositorio correspondiente a la **Práctica A de Filogenética Computacional**, centrada en el análisis del gen mitocondrial `COX1` de cinco especies de primates (*Homo sapiens*, *Pan troglodytes*, *Gorilla gorilla*, *Pongo pygmaeus* e *Hylobates lar*), la revisión del flujo UPGMA proporcionado y la implementación propia del algoritmo **Neighbor-Joining (NJ)**.

## Estructura del repositorio

- `codigo_proporcionado/`: material de partida sin modificar y sus artefactos generados.
  - `genbank/`: registros GenBank completos (`sequence_NC_*.gb`).
  - `procesar_datos.py`: extracción/validación de `COX1`, alineamiento múltiple, cálculo de distancia *p* y UPGMA.
  - `generar_animacion.py`: generación de la animación paso a paso y gráfica final de UPGMA.
- `codigo_propio/`: desarrollo e implementación propia.
  - [`neighbor_joining.py`](codigo_propio/neighbor_joining.py): módulo propio con validación de matriz de distancias, algoritmo Neighbor-Joining paso a paso, exportación Newick y visualización.
  - [`desarrollo_practica.ipynb`](codigo_propio/desarrollo_practica.ipynb): cuaderno documentado con las tres actividades de la práctica (revisión de UPGMA, implementación de NJ, pruebas de verificación y comparación).
  - `arbol-nj.nwk`, `arbol-nj.png`, `comparacion-upgma-nj.png`: salidas generadas por la implementación propia.

## Requisitos

- Python `>= 3.14` (gestión de entorno con `uv` / `pyproject.toml`)
- Bibliotecas: `biopython`, `numpy`, `matplotlib`, `pillow`, `jupyter`

## Ejecución

1. **Scripts proporcionados** (desde la raíz del proyecto):
   ```bash
   python codigo_proporcionado/procesar_datos.py
   python codigo_proporcionado/generar_animacion.py
   ```
2. **Implementación propia de Neighbor-Joining**:
   ```bash
   python codigo_propio/neighbor_joining.py
   ```
3. **Cuaderno completo de la práctica**:
   Abrir y ejecutar `codigo_propio/desarrollo_practica.ipynb`.

## Declaración sobre uso de IA

Se han utilizado herramientas de inteligencia artificial como apoyo en la estructuración del repositorio, la documentación y la verificación de pruebas, habiendo sido todo el código ejecutado y comprobado en este entorno.
