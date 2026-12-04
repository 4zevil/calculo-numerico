
"""
x1 + 3x2 +  x3 = 5
2x1 +  x2 + 3x3 = 6
3x1 + 2x2 +  x3 = 6
 
Autovalores, raio espectral e condicionamento (só com `math`).
"""
import math
 
A = [[1, 3, 1],
     [2, 1, 3],
     [3, 2, 1]]
b = [5, 6, 6]
 
 
# ---------------- autovalores de uma matriz 3x3 ----------------
def autovalores(M):
    """Raízes do polinômio característico  z³ - tr z² + c2 z - det  (Durand-Kerner)."""
    tr = M[0][0] + M[1][1] + M[2][2]
    c2 = sum(M[i][i] * M[j][j] - M[i][j] * M[j][i] for i, j in ((0, 1), (0, 2), (1, 2)))
    det = (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
           - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
           + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))
    p = lambda z: z**3 - tr * z**2 + c2 * z - det
    s = 1 + max(abs(tr), abs(c2) ** 0.5, abs(det) ** (1 / 3))
    r = [s * (0.4 + 0.9j) ** k for k in range(3)]
    for _ in range(1000):
        r = [r[i] - p(r[i]) / ((r[i] - r[(i + 1) % 3]) * (r[i] - r[(i + 2) % 3]))
             for i in range(3)]
    return [z.real if abs(z.imag) < 1e-9 else z for z in r]
 
 
def raio(M):
    return max(abs(z) for z in autovalores(M))
 
 
def transposta(M):
    return [[M[j][i] for j in range(3)] for i in range(3)]
 
 
def produto(X, Y):
    return [[sum(X[i][k] * Y[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
 
 
def cond(M):                       # cond_2 = sqrt(lambda_max / lambda_min) de MᵀM
    ev = [z.real if isinstance(z, complex) else z for z in autovalores(produto(transposta(M), M))]
    return math.sqrt(max(ev) / min(ev))
 
 
# ---------------- matrizes de iteração ----------------
def B_jacobi(M):                   # B = -D⁻¹ (L + U)
    return [[0 if i == j else -M[i][j] / M[i][i] for j in range(3)] for i in range(3)]
 
 
def B_gauss_seidel(M):             # B = -(D + L)⁻¹ U   (substituição direta, coluna a coluna)
    B = [[0] * 3 for _ in range(3)]
    for j in range(3):
        u = [M[i][j] if i < j else 0 for i in range(3)]
        y = [0] * 3
        for i in range(3):
            y[i] = (u[i] - sum(M[i][k] * y[k] for k in range(i))) / M[i][i]
        for i in range(3):
            B[i][j] = -y[i]
    return B
 
 
# ---------------- métodos iterativos ----------------
def jacobi(M, c, tol=1e-8, max_it=1000):
    x = [0, 0, 0]
    for k in range(1, max_it + 1):
        novo = [(c[i] - sum(M[i][j] * x[j] for j in range(3) if j != i)) / M[i][i]
                for i in range(3)]
        if max(abs(a - b_) for a, b_ in zip(novo, x)) < tol:
            return novo, k
        x = novo
    return x, max_it
 
 
def gauss_seidel(M, c, tol=1e-8, max_it=1000):
    x = [0, 0, 0]
    for k in range(1, max_it + 1):
        ant = x[:]
        for i in range(3):
            x[i] = (c[i] - sum(M[i][j] * x[j] for j in range(3) if j != i)) / M[i][i]
        if max(abs(a - b_) for a, b_ in zip(x, ant)) < tol:
            return x, k
    return x, max_it
 
 
def relatorio(titulo, M, c):
    rj, rg = raio(B_jacobi(M)), raio(B_gauss_seidel(M))
    print(f"\n--- {titulo}")
    print(f"rho(B_Jacobi) = {rj:.4f} | rho(B_Gauss-Seidel) = {rg:.4f}")
    for nome, r, f in (("Jacobi", rj, jacobi), ("Gauss-Seidel", rg, gauss_seidel)):
        if r < 1:
            x, k = f(M, c)
            print(f"  {nome:<13}: converge em {k:>3} it. -> x = {[round(v, 6) for v in x]}")
        else:
            print(f"  {nome:<13}: DIVERGE (rho >= 1)")
    return rj, rg
 
 
# ---------------- análise ----------------
print("Autovalores de A:", [f"{z:.4f}" for z in autovalores(A)])
print(f"rho(A) = {raio(A):.4f} | cond(A) = {cond(A):.4f}")
 
# 1) sistema como está
relatorio("Sistema original", A, b)
 
# 2) pré-condicionamento por permutação de linhas (pivoteamento): testa as 6 ordens
print("\nPermutações de linhas (ordem das equações) -> rho(B):")
melhor = None
for perm in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
    Ap = [A[i] for i in perm]
    if any(Ap[i][i] == 0 for i in range(3)):
        continue
    rj, rg = raio(B_jacobi(Ap)), raio(B_gauss_seidel(Ap))
    print(f"  linhas {tuple(i + 1 for i in perm)}: Jacobi {rj:7.4f} | Gauss-Seidel {rg:7.4f}")
    if melhor is None or rg < melhor[0]:
        melhor = (rg, perm)
perm = melhor[1]
relatorio(f"Linhas reordenadas {tuple(i + 1 for i in perm)}", [A[i] for i in perm], [b[i] for i in perm])
 
# 3) pré-condicionamento pelas equações normais: AᵀA x = Aᵀb  (simétrica definida positiva)
At = transposta(A)
N = produto(At, A)
c = [sum(At[i][k] * b[k] for k in range(3)) for i in range(3)]
print(f"\nEquações normais: AᵀA = {N}, Aᵀb = {c}")
print(f"cond(AᵀA) = {cond(N):.4f} (=cond(A)² = {cond(A) ** 2:.4f}) | autovalores: "
      f"{[round(z, 4) for z in autovalores(N)]}")
relatorio("Equações normais AᵀA x = Aᵀb", N, c)
 
