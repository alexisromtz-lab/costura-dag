"""Cruce exacto 168 = |GL(3,F2)| = |PGL(3,F2)| = |Aut(PG(2,2))| (accion natural)
frente a las 14 orbitas de GL(3,F2) por conjugacion en gl(3,F2) (pestana 1)."""
import itertools

q = 2
n = 3


def mat_from_int(v):
    return tuple(tuple((v >> (3 * i + j)) & 1 for j in range(n)) for i in range(n))


def mul(A, B):
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(n)) % 2 for j in range(n))
                 for i in range(n))


def det(A):
    if n == 1:
        return A[0][0]
    s = 0
    for j in range(n):
        if A[0][j]:
            minor = tuple(row[:j] + row[j + 1:] for row in A[1:])
            s ^= det(minor) if False else (det(minor) & 1)
    return s


def inv(A):
    aug = [list(A[i]) + [1 if i == j else 0 for j in range(n)] for i in range(n)]
    for c in range(n):
        piv = next((r for r in range(c, n) if aug[r][c]), None)
        if piv is None:
            return None
        aug[c], aug[piv] = aug[piv], aug[c]
        for r in range(n):
            if r != c and aug[r][c]:
                aug[r] = [(x ^ y) for x, y in zip(aug[r], aug[c])]
    return tuple(tuple(aug[i][n:]) for i in range(n))


GL = [mat_from_int(v) for v in range(2 ** 9) if inv(mat_from_int(v))]
print("|GL(3,F2)| =", len(GL), "= 7*6*4 =", 7 * 6 * 4)

vistos = set()
tamanos = []
for v in range(2 ** 9):
    if v in vistos:
        continue
    A = mat_from_int(v)
    orb = {tuple(tuple(x) for x in mul(mul(g, A), inv(g))) for g in GL}
    vistos |= {sum(1 << (3 * i + j) for i in range(n) for j in range(n) if B[i][j]) for B in orb}
    tamanos.append(len(orb))
print("orbitas por conjugacion en gl(3,F2):", len(tamanos), "suma de tamanos:", sum(tamanos))
print("tamanos:", sorted(tamanos, reverse=True))
print("estabilizadores:", sorted({168 // t for t in tamanos}, reverse=True))
print("168/14 =", 168 // 14, "-> estabilizador de la orbita generica")
