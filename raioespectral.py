import math

# Coeficientes do sistema linear:

a11, a12, a13, a14, b1 = 18, 3, 2, 2, 650
a21, a22, a23, a24, b2 = 3, 14, 2, 5, 720
a31, a32, a33, a34, b3 = 2, 4, 16, 6, 750
a41, a42, a43, a44, b4 = 2, 3, 6, 24, 990

precisao = 0.0000001
max_iter = 100


# ---------------------------------------------------------------
# Funções auxiliares de matrizes (puro Python)
# ---------------------------------------------------------------
def matmul(X, Y):
    n, m, p = len(X), len(Y), len(Y[0])
    return [[sum(X[i][k] * Y[k][j] for k in range(m)) for j in range(p)] for i in range(n)]


def inversa_triangular_inferior(L):
    """Inversa de uma matriz triangular inferior (substituição direta)."""
    n = len(L)
    inv = [[0.0] * n for _ in range(n)]
    for col in range(n):
        for i in range(n):
            e = 1.0 if i == col else 0.0
            soma = sum(L[i][j] * inv[j][col] for j in range(i))
            inv[i][col] = (e - soma) / L[i][i]
    return inv


# ---------------------------------------------------------------
# Passo A: montar matriz A e vetor b
# ---------------------------------------------------------------
A = [
    [a11, a12, a13, a14],
    [a21, a22, a23, a24],
    [a31, a32, a33, a34],
    [a41, a42, a43, a44],
]
b = [b1, b2, b3, b4]
n = len(b)


# ---------------------------------------------------------------
# Passo B: decompor A = D + L + U
# ---------------------------------------------------------------
D = [[A[i][j] if i == j else 0.0 for j in range(n)] for i in range(n)]
L = [[A[i][j] if i > j else 0.0 for j in range(n)] for i in range(n)]
U = [[A[i][j] if i < j else 0.0 for j in range(n)] for i in range(n)]


# ---------------------------------------------------------------
# Passo C: construir T = -(D+L)^-1 U
# ---------------------------------------------------------------
DL = [[D[i][j] + L[i][j] for j in range(n)] for i in range(n)]
DL_inv = inversa_triangular_inferior(DL)
T = [[-v for v in linha] for linha in matmul(DL_inv, U)]


# ---------------------------------------------------------------
# Passo D: autovalores de T pelo método QR
# (Gram-Schmidt modificado; blocos 2x2 tratam autovalores complexos)
# ---------------------------------------------------------------
def decomposicao_qr(M):
    n = len(M)
    Q = [[0.0] * n for _ in range(n)]
    R = [[0.0] * n for _ in range(n)]
    V = [[M[i][j] for i in range(n)] for j in range(n)]  # colunas de M
    for j in range(n):
        for k in range(j):
            R[k][j] = sum(Q[i][k] * V[j][i] for i in range(n))
            for i in range(n):
                V[j][i] -= R[k][j] * Q[i][k]
        norma = sum(v * v for v in V[j]) ** 0.5
        R[j][j] = norma
        for i in range(n):
            Q[i][j] = V[j][i] / norma if norma > 1e-300 else 0.0
    return Q, R


def extrair_autovalores(M, tol=1e-12):
    n = len(M)
    autovalores = []
    i = 0
    while i < n:
        if i < n - 1 and abs(M[i + 1][i]) > tol:
            a, b_, c, d = M[i][i], M[i][i + 1], M[i + 1][i], M[i + 1][i + 1]
            tr, det = a + d, a * d - b_ * c
            disc = tr * tr - 4 * det
            if disc >= 0:
                s = math.sqrt(disc)
                autovalores += [((tr + s) / 2, 0.0), ((tr - s) / 2, 0.0)]
            else:
                s = math.sqrt(-disc)
                autovalores += [(tr / 2, s / 2), (tr / 2, -s / 2)]
            i += 2
        else:
            autovalores.append((M[i][i], 0.0))
            i += 1
    return autovalores  # lista de pares (parte real, parte imaginária)


def autovalores_qr(M, max_it=5000, tol=1e-12):
    Ak = [linha[:] for linha in M]
    anterior = None
    for _ in range(max_it):
        Q, R = decomposicao_qr(Ak)
        Ak = matmul(R, Q)
        atual = sorted(extrair_autovalores(Ak), key=lambda z: (round(z[0], 9), round(z[1], 9)))
        if anterior is not None and len(atual) == len(anterior):
            if max(math.hypot(x[0] - y[0], x[1] - y[1]) for x, y in zip(atual, anterior)) < tol:
                break
        anterior = atual
    return extrair_autovalores(Ak)


autovalores = autovalores_qr(T)


# ---------------------------------------------------------------
# Passo E: raio espectral
# ---------------------------------------------------------------
rho = max(math.hypot(re, im) for re, im in autovalores)


# ---------------------------------------------------------------
# Métodos de solução
# ---------------------------------------------------------------
def gauss_seidel(A, b, precisao, max_iter):
    n = len(b)
    x = [0.0] * n
    erro = float("inf")
    for it in range(1, max_iter + 1):
        x_ant = x[:]
        for i in range(n):
            soma = sum(A[i][j] * x[j] for j in range(n) if j != i)
            x[i] = (b[i] - soma) / A[i][i]
        erro = max(abs(x[i] - x_ant[i]) for i in range(n))
        if erro < precisao:
            return x, it, erro
    return x, max_iter, erro


def gauss_pivotamento(A, b):
    n = len(b)
    M = [A[i][:] + [b[i]] for i in range(n)]
    for k in range(n):
        p = max(range(k, n), key=lambda i: abs(M[i][k]))
        if abs(M[p][k]) < 1e-15:
            raise ValueError("Matriz singular")
        M[k], M[p] = M[p], M[k]
        for i in range(k + 1, n):
            f = M[i][k] / M[k][k]
            for j in range(k, n + 1):
                M[i][j] -= f * M[k][j]
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        x[i] = (M[i][n] - sum(M[i][j] * x[j] for j in range(i + 1, n))) / M[i][i]
    return x


# ---------------------------------------------------------------
# Passo F: decisão rho(T) < 1 ?
# ---------------------------------------------------------------
print("Autovalores de T (método QR):")
for re, im in autovalores:
    if abs(im) < 1e-10:
        print(f"  {re:.8f}")
    else:
        print(f"  {re:.8f} {im:+.8f}i")
print(f"Raio espectral rho(T) = {rho:.8f}")

if rho < 1:
    # Passo G: Gauss-Seidel
    print("rho(T) < 1  ->  Gauss-Seidel converge.\n")
    x, iteracoes, erro = gauss_seidel(A, b, precisao, max_iter)
    metodo = f"Gauss-Seidel ({iteracoes} iterações, erro final {erro:.2e})"
    if erro >= precisao:
        metodo += " - AVISO: precisão não atingida em max_iter"
else:
    # Passo H: método direto
    print("rho(T) >= 1  ->  Gauss-Seidel não converge; usando Gauss com pivotamento.\n")
    x = gauss_pivotamento(A, b)
    metodo = "Gauss com pivotamento parcial (método direto)"


# ---------------------------------------------------------------
# Passo I: verificar erro e resíduo
# ---------------------------------------------------------------
residuo = [sum(A[i][j] * x[j] for j in range(n)) - b[i] for i in range(n)]
x_ref = gauss_pivotamento(A, b)
erro_ref = max(abs(x[i] - x_ref[i]) for i in range(n))

# ---------------------------------------------------------------
# Passo J: apresentar solução
# ---------------------------------------------------------------
print(f"Método usado: {metodo}\n")
print("Solução:")
for i, xi in enumerate(x, 1):
    print(f"  x{i} = {xi:.8f}")
print("\nResíduo |Ax - b|:")
for i, r in enumerate(residuo, 1):
    print(f"  linha {i}: {abs(r):.2e}")
print(f"\nMaior diferença em relação ao método direto: {erro_ref:.2e}")