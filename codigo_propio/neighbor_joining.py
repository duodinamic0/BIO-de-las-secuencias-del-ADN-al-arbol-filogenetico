"""Implementación propia del algoritmo Neighbor-Joining (Saitou & Nei, 1987).

Módulo desarrollado para la Práctica A de Filogenética Computacional.
Lee una matriz de distancias, valida sus propiedades matemáticas, ejecuta el
algoritmo Neighbor-Joining registrando todas las iteraciones y exporta el árbol
resultante en formato Newick junto con su representación gráfica.
"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
from Bio import Phylo


def leer_matriz_distancias(ruta_csv: str | Path) -> tuple[list[str], np.ndarray]:
    """Lee una matriz de distancias desde un archivo CSV con cabecera de especies."""
    ruta = Path(ruta_csv)
    with ruta.open("r", encoding="utf-8", newline="") as handle:
        filas = [fila for fila in csv.reader(handle) if fila]

    if len(filas) < 2:
        raise ValueError("El archivo CSV debe contener cabecera y al menos una fila.")

    etiquetas_col = [c.strip() for c in filas[0][1:]]
    etiquetas_fila: list[str] = []
    datos: list[list[float]] = []

    for fila in filas[1:]:
        etiquetas_fila.append(fila[0].strip())
        datos.append([float(valor) for valor in fila[1:]])

    if etiquetas_fila != etiquetas_col:
        raise ValueError(
            "Las etiquetas de filas y columnas no coinciden en orden o nombre: "
            f"{etiquetas_fila} vs {etiquetas_col}"
        )

    matriz = np.array(datos, dtype=float)
    return etiquetas_fila, matriz


def validar_matriz_distancias(
    etiquetas: list[str],
    matriz: np.ndarray,
    tol: float = 1e-9,
) -> None:
    """Comprueba que la matriz sea cuadrada, simétrica, de diagonal nula y no negativa."""
    if matriz.ndim != 2 or matriz.shape[0] != matriz.shape[1]:
        raise ValueError(f"La matriz debe ser cuadrada; forma recibida: {matriz.shape}.")

    n = matriz.shape[0]
    if len(etiquetas) != n:
        raise ValueError(
            f"El número de etiquetas ({len(etiquetas)}) no coincide con la dimensión ({n})."
        )

    if n < 2:
        raise ValueError("Se necesitan al menos 2 taxones para construir un árbol.")

    if not np.all(np.isfinite(matriz)):
        raise ValueError("La matriz contiene valores no finitos (NaN o Inf).")

    diagonal = np.diag(matriz)
    if np.any(np.abs(diagonal) > tol):
        raise ValueError(
            f"La diagonal principal debe ser nula (tolerancia={tol}); valores: {diagonal}."
        )

    if not np.allclose(matriz, matriz.T, rtol=0.0, atol=tol):
        diff_max = float(np.max(np.abs(matriz - matriz.T)))
        raise ValueError(
            f"La matriz no es simétrica (desviación máxima={diff_max:.3e} > {tol})."
        )

    if np.any(matriz < -tol):
        min_val = float(np.min(matriz))
        raise ValueError(
            f"La matriz contiene distancias negativas ({min_val:.3e} < -{tol})."
        )


def calcular_matriz_q(matriz: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Calcula el vector de sumas de distancias r y la matriz de selección Q."""
    n = matriz.shape[0]
    r = np.sum(matriz, axis=1)
    q = np.zeros_like(matriz, dtype=float)

    for i in range(n):
        for j in range(n):
            if i != j:
                q[i, j] = (n - 2) * matriz[i, j] - r[i] - r[j]

    return q, r


def _formatear_etiqueta_newick(nombre: str) -> str:
    """Reemplaza espacios por guiones bajos para compatibilidad Newick."""
    return nombre.strip().replace(" ", "_")


def neighbor_joining(
    etiquetas: list[str],
    matriz: np.ndarray,
    tol: float = 1e-9,
) -> dict[str, Any]:
    """Ejecuta el algoritmo Neighbor-Joining y registra cada iteración.

    Devuelve un diccionario con:
    - 'newick': cadena Newick del árbol resultante.
    - 'pasos': lista con el detalle de cada iteración (matriz Q, par, ramas, distancias).
    - 'union_final': detalle de la unión de los dos últimos nodos activos.
    """
    matriz_actual = np.array(matriz, dtype=float, copy=True)
    validar_matriz_distancias(etiquetas, matriz_actual, tol=tol)

    # Limpieza de ruido numérico muy pequeño bajo tolerancia
    np.fill_diagonal(matriz_actual, 0.0)
    matriz_actual = 0.5 * (matriz_actual + matriz_actual.T)
    matriz_actual[np.abs(matriz_actual) <= tol] = 0.0

    activos = list(etiquetas)
    newicks = {etiqueta: _formatear_etiqueta_newick(etiqueta) for etiqueta in activos}
    pasos: list[dict[str, Any]] = []
    contador = 0

    while len(activos) > 2:
        contador += 1
        n = len(activos)
        q, r = calcular_matriz_q(matriz_actual)

        # Selección determinista del par (i < j) con menor valor Q[i, j]
        mejor_clave = None
        mejor_par = (0, 1)
        for i in range(n):
            for j in range(i + 1, n):
                clave = (round(float(q[i, j]), 12), activos[i], activos[j])
                if mejor_clave is None or clave < mejor_clave:
                    mejor_clave = clave
                    mejor_par = (i, j)

        i, j = mejor_par
        nodo_a, nodo_b = activos[i], activos[j]
        d_ab = float(matriz_actual[i, j])
        q_min = float(q[i, j])

        # Longitudes de las dos ramas nuevas hacia el nodo interno u
        rama_a = 0.5 * d_ab + (float(r[i]) - float(r[j])) / (2.0 * (n - 2))
        rama_b = d_ab - rama_a

        # Distancias del nuevo nodo u al resto de nodos activos k
        indices_restantes = [k for k in range(n) if k not in (i, j)]
        nuevas_distancias: dict[str, float] = {}
        for k in indices_restantes:
            d_uk = 0.5 * (
                float(matriz_actual[i, k]) + float(matriz_actual[j, k]) - d_ab
            )
            nuevas_distancias[activos[k]] = d_uk

        nuevo_nodo = f"NJ{contador}"
        pasos.append(
            {
                "paso": contador,
                "nodos_activos": list(activos),
                "matriz_distancias": matriz_actual.copy(),
                "r": r.copy(),
                "matriz_Q": q.copy(),
                "par_seleccionado": (nodo_a, nodo_b),
                "q_min": q_min,
                "distancia_par": d_ab,
                "nuevo_nodo": nuevo_nodo,
                "rama_a": rama_a,
                "rama_b": rama_b,
                "nuevas_distancias": dict(nuevas_distancias),
            }
        )

        # Actualizar representación Newick
        newicks[nuevo_nodo] = (
            f"({newicks[nodo_a]}:{rama_a:.9f},{newicks[nodo_b]}:{rama_b:.9f})"
        )

        # Construir la matriz reducida con los nodos restantes + nuevo_nodo
        nuevos_activos = [activos[k] for k in indices_restantes] + [nuevo_nodo]
        m_nueva = np.zeros((len(nuevos_activos), len(nuevos_activos)), dtype=float)
        for idx_a, k_a in enumerate(indices_restantes):
            for idx_b, k_b in enumerate(indices_restantes):
                m_nueva[idx_a, idx_b] = matriz_actual[k_a, k_b]

        idx_u = len(nuevos_activos) - 1
        for idx_k, k in enumerate(indices_restantes):
            d_uk = nuevas_distancias[activos[k]]
            m_nueva[idx_u, idx_k] = d_uk
            m_nueva[idx_k, idx_u] = d_uk

        activos = nuevos_activos
        matriz_actual = m_nueva

    # Unión final cuando quedan exactamente 2 nodos activos
    nodo_1, nodo_2 = activos[0], activos[1]
    d_final = float(matriz_actual[0, 1])
    rama_1 = 0.5 * d_final
    rama_2 = d_final - rama_1
    newick_final = f"({newicks[nodo_1]}:{rama_1:.9f},{newicks[nodo_2]}:{rama_2:.9f});"

    union_final = {
        "nodos": (nodo_1, nodo_2),
        "distancia": d_final,
        "rama_1": rama_1,
        "rama_2": rama_2,
    }

    return {
        "newick": newick_final,
        "pasos": pasos,
        "union_final": union_final,
    }


def exportar_newick(newick: str, ruta_salida: str | Path) -> Path:
    """Guarda el árbol en formato Newick en la ruta indicada."""
    ruta = Path(ruta_salida)
    ruta.parent.mkdir(parents=True, exist_ok=True)
    ruta.write_text(newick.strip() + "\n", encoding="utf-8")
    return ruta


def graficar_arbol_nj(
    ruta_nwk: str | Path,
    ruta_png: str | Path | None = None,
    titulo: str = "Árbol filogenético Neighbor-Joining (COX1)",
) -> plt.Figure:
    """Representa gráficamente un árbol Newick usando Bio.Phylo y Matplotlib."""
    arbol = Phylo.read(str(ruta_nwk), "newick")
    fig, ax = plt.subplots(figsize=(9, 5), facecolor="#f9fbfd")
    Phylo.draw(
        arbol,
        axes=ax,
        do_show=False,
        label_func=lambda c: c.name.replace("_", " ") if c.is_terminal() else None,
        show_confidence=False,
    )
    ax.set_title(titulo, fontsize=13, fontweight="bold", color="#18324b", pad=12)
    ax.set_xlabel("Longitud de rama (distancia p)", fontsize=10, color="#244a66")
    ax.set_ylabel("")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()

    if ruta_png is not None:
        ruta_img = Path(ruta_png)
        ruta_img.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(ruta_img, dpi=170)

    return fig


if __name__ == "__main__":
    base = Path(__file__).resolve().parent
    ruta_csv = base.parent / "codigo_proporcionado" / "distancias.csv"
    etiquetas, matriz = leer_matriz_distancias(ruta_csv)
    resultado = neighbor_joining(etiquetas, matriz)
    ruta_nwk = exportar_newick(resultado["newick"], base / "arbol-nj.nwk")
    fig = graficar_arbol_nj(ruta_nwk, base / "arbol-nj.png")
    plt.close(fig)
    print("Newick NJ:", resultado["newick"])
