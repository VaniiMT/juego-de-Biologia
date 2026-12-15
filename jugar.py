import tkinter as tk
from tkinter import ttk
import matplotlib.pyplot as plt
import networkx as nx
from algoritmos import (G, TOTAL, MAX_CODONS, ADN_Polimerasa, ARN_Polimerasa, Ribosoma, Completo, Guardar, Pista, Tabulacion)

adn = "ATG"
proteoma = {}  #Nº de descubrimientos
tabla = Tabulacion(proteoma)  #Por rama, peptidos no descubiertos.



#






def Actualizar(mensaje=""):
    secuencia.set(" ".join(adn[i:i+3] for i in range(0, len(adn), 3)))
    arn.set(" ".join(ARN_Polimerasa(adn)[i:i+3] for i in range(0, len(adn), 3)))
    peptido.set(Ribosoma(adn))
    progreso.set(f"Descubiertos: {len(proteoma)} / {TOTAL}  |  Pendientes: {tabla['M']}")
    estado.set(mensaje)
    for boton in botones:
        boton.config(state="disabled" if Completo(adn) or len(adn) == MAX_CODONS * 3 else "normal")
    undo.config(state="disabled" if len(adn) == 3 or Completo(adn) else "normal")
    for fila in coleccion.get_children():
        coleccion.delete(fila)
    for p, count in sorted(proteoma.items()):
        coleccion.insert("", "end", values=(p, count))


def Agregar(base):
    global adn
    if Completo(adn) or len(adn) >= MAX_CODONS * 3:
        return
    adn = ADN_Polimerasa(adn, base)
    if Completo(adn):
        nuevo = Guardar(adn, proteoma, tabla)
        mensaje = "¡Nuevo péptido!" if nuevo else "Ya descubierto: frecuencia +1."
        Actualizar(mensaje + " Pulsa Nueva cadena para continuar.")
    elif len(adn) == MAX_CODONS * 3:
        Actualizar("El último codón debe ser STOP. Deshaz una base o pide una pista.")
    else:
        Actualizar("Añade bases o termina con TAA, TAG o TGA.")


def Deshacer():
    global adn
    if len(adn) > 3 and not Completo(adn):
        adn = adn[:-1]
        Actualizar("Última base eliminada.")


def Nueva():
    global adn
    adn = "ATG"
    Actualizar("ATG es fijo. Añade hasta tres codones más y termina con STOP.")


def Mostrar_Grafo():
    # Mostrar solo la rama actual del grafo de 422 nodos.
    p = Ribosoma(adn)
    if p not in G:
        p = p[:MAX_CODONS-1]  # Cuarto codon invalido: mostrar la ultima rama valida.
    vecinos = list(G.successors(p))
    # Mostrar solo las aristas que salen del peptido actual.
    vista = nx.DiGraph([(p, v) for v in vecinos])
    fig, ax = plt.subplots(figsize=(9, 7))
    pos = nx.circular_layout(vecinos, scale=1)
    pos[p] = (0, 0) if len(vecinos) > 1 else (-1, 0)
    if len(vecinos) == 1:
        pos[vecinos[0]] = (1, 0)
    # La tabla de pendientes tambien se muestra en el grafo.
    pendientes = {v: tabla[v] if v != "STOP" else int(p not in proteoma) for v in vista}
    colores = ["#e6b45a" if v == p else "#dddddd" if pendientes[v] == 0 else "#92d3b4" for v in vista]
    nombres = {v: f"{v}\n{pendientes[v]}" for v in vista}
    nx.draw(vista, pos, ax=ax, labels=nombres, node_color=colores,
            node_size=1400, font_size=9, arrowsize=15)
    etiquetas = {(p, v): G[p][v]["codones"][0] for v in vecinos}
    nx.draw_networkx_edge_labels(vista, pos, edge_labels=etiquetas, ax=ax,
                                 font_size=8, rotate=False)
    ax.set_title(f"Rama actual: {p}\nGrafo completo: {G.number_of_nodes()} nodos | {G.number_of_edges()} aristas")
    fig.text(.5, .04, "Dorado = actual | Verde = pendientes | Gris = rama completada\nLas aristas muestran un codón de ejemplo. Los valores incluyen todos los descendientes.", ha="center")
    fig.tight_layout(rect=(0, .11, 1, 1))
    plt.show(block=False)


if __name__ == "__main__":
    root = tk.Tk()
    root.title("DNA Lab")
    root.geometry("620x570")
    root.minsize(540, 540)
    panel = ttk.Frame(root, padding=18)
    panel.pack(fill="both", expand=True)
    secuencia, arn, peptido, progreso, estado = [tk.StringVar() for _ in range(5)]
    ttk.Label(panel, text="DNA LAB", font=("Arial", 22, "bold")).pack()
    ttk.Label(panel, textvariable=progreso, font=("Arial", 15, "bold")).pack(pady=5)
    ttk.Label(panel, text="Descubre todos los péptidos. Máximo 4 codones, incluido STOP.").pack()
    for titulo, variable in [("ADN", secuencia), ("ARN", arn), ("Péptido", peptido)]:
        ttk.Label(panel, text=titulo).pack(pady=(8, 0))
        ttk.Label(panel, textvariable=variable, font=("Consolas", 19, "bold")).pack()
    fila = ttk.Frame(panel)
    fila.pack(fill="x", pady=12)
    botones = []
    for base in "ATCG":
        boton = ttk.Button(fila, text=base, command=lambda b=base: Agregar(b))
        boton.pack(side="left", expand=True, fill="x", padx=3)
        botones.append(boton)
    fila = ttk.Frame(panel)
    fila.pack(fill="x")
    undo = ttk.Button(fila, text="Deshacer", command=Deshacer)
    undo.pack(side="left", expand=True, fill="x", padx=3)
    for titulo, accion in [("Nueva cadena", Nueva), ("Pista (DFS)", lambda: estado.set(Pista(adn, proteoma, tabla))), ("Grafo", Mostrar_Grafo)]:
        ttk.Button(fila, text=titulo, command=accion).pack(side="left", expand=True, fill="x", padx=3)
    ttk.Label(panel, textvariable=estado, wraplength=500).pack(pady=12)
    ttk.Label(panel, text="Colección (tabla hash): péptido → frecuencia").pack(anchor="w")
    coleccion = ttk.Treeview(panel, columns=("p", "count"), show="headings", height=5)
    coleccion.heading("p", text="Péptido (clave)")
    coleccion.heading("count", text="Frecuencia (valor)")
    coleccion.column("p", anchor="center", width=160)
    coleccion.column("count", anchor="center", width=160)
    coleccion.pack(fill="both", expand=True)
    Nueva()
    root.mainloop()

