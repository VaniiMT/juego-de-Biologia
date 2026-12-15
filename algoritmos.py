from Bio.Data import CodonTable
from Bio.Seq import Seq
import networkx as nx
MAX_CODONS = 4  #n me peta. O(20^n-2)
codones = CodonTable.standard_dna_table.forward_table
stop = CodonTable.standard_dna_table.stop_codons


#Ser = TCT, TCC, TCA, TCG, AGT, AGC
opciones = {}
for codon, aminoacido in codones.items():
    if aminoacido not in opciones:
        opciones[aminoacido] = []
        opciones[aminoacido].append(codon)


#2.GRAFO NODO:peptido ; ARISTA:codon
def Crear_Grafo():
    grafo = nx.DiGraph()
    nivel = ["M"]  # ATG produce metionina.

    for longitud in range(1, MAX_CODONS):
        siguiente = []
        for peptido in nivel:
            grafo.add_edge(peptido, "STOP", codones=stop)

            # Reservamos un codon para STOP.
            if longitud < MAX_CODONS - 1:
                for aminoacido in sorted(opciones):
                    nuevo = peptido + aminoacido
                    grafo.add_edge(peptido, nuevo, codones=opciones[aminoacido])
                    siguiente.append(nuevo)

        nivel = siguiente
    return grafo
G = Crear_Grafo()


#TABULACION: Calcular descubrimientos pendientes de abajo arriba.
def Tabulacion(proteoma):
    tabla = {}
    #Padres de hijos
    for peptido in sorted(G.nodes, key=len, reverse=True):
        if peptido == "STOP":
            continue

        if peptido in proteoma:
            tabla[peptido] = 0
        else:
            tabla[peptido] = 1

        #Reutilizar los resultados de los hijos.
        for vecino in G.successors(peptido):
            if vecino != "STOP":
                tabla[peptido] += tabla[vecino]
    return tabla
TOTAL = Tabulacion({})["M"]  #421


#BIOLOGIA Y REGLAS
def ADN_Polimerasa(adn, base):
    if base not in ("A", "T", "C", "G"):
        return adn
    if len(adn) >= MAX_CODONS * 3 or Completo(adn):
        return adn
    return adn + base
def ARN_Polimerasa(adn):
    return str(Seq(adn).transcribe())
def Ribosoma(adn):
    #Ignorar temporalmente el ultimo codon si esta incompleto.
    longitud = len(adn) - len(adn) % 3
    completo = adn[:longitud]
    arn = ARN_Polimerasa(completo)
    return str(Seq(arn).translate(to_stop=True))


def Completo(adn):
    #Validar
    if len(adn) < 6 or len(adn) > MAX_CODONS * 3:
        return False
    if len(adn) % 3 != 0:
        return False
    if not adn.startswith("ATG"):
        return False
    if adn[-3:] not in stop:
        return False

    for i in range(0, len(adn) - 3, 3):
        codon = adn[i:i+3]
        if codon not in codones:
            return False
    return True


#HASH: Guardar el peptido y frecuencia.
def Guardar(adn, proteoma, tabla):
    if not Completo(adn):
        return False

    peptido = Ribosoma(adn)
    if peptido in proteoma:
        proteoma[peptido] += 1
        return False  #Duplicado

    proteoma[peptido] = 1 #Agregar nuevo peptido

    #Actualizar solo el peptido y sus padres.
    #MAE modifica M, MA y MAE.
    for i in range(1, len(peptido) + 1):
        prefijo = peptido[:i]
        tabla[prefijo] -= 1
    return True



def DFS_Poda(peptido, parcial, proteoma, tabla):
    if tabla[peptido] == 0:
        return None  #Podado, no hay peptidos nuevos en esta rama.

    for vecino in G.successors(peptido):
        if vecino == "STOP":
            if peptido in proteoma:
                continue  #Duplicado
        elif tabla[vecino] == 0:
            continue  #Podar

        for codon in G[peptido][vecino]["codones"]:
            if not codon.startswith(parcial):
                continue  #incompatible con el ADN insertado hasta ahora.

            if vecino == "STOP":
                return codon  #final valido y nuevo.

            resto = DFS_Poda(vecino, "", proteoma, tabla) #Guardar el resto de la ruta hacia un peptido nuevo.
            return codon + resto #Devolver la ruta completa hacia un peptido nuevo.

    return None  #Ninguna arista compatible desde la posicion actual.





#Cometarios dependiendo de DPS
def Pista(adn, proteoma, tabla):
    if tabla["M"] == 0:
        return "Colección completa!"
    if Completo(adn):
        return "Empieza una cadena nueva."
    if len(adn) >= MAX_CODONS * 3 or not adn.startswith("ATG"):
        return "Deshaz una base y vuelve a pedir una pista."

    longitud = len(adn) - len(adn) % 3
    completo = adn[:longitud]
    parcial = adn[longitud:]
    peptido = Ribosoma(completo)

    if peptido not in tabla:
        return "Deshaz una base y vuelve a pedir una pista."

    solucion = DFS_Poda(peptido, parcial, proteoma, tabla)
    if solucion is None:
        return "Deshaz una base y vuelve a pedir una pista."

    agregar = solucion[len(parcial):3]
    objetivo = Ribosoma(completo + solucion)
    return "Añade: " + agregar + " | Descubre: " + objetivo