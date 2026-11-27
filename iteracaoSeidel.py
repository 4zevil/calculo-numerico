# Coeficientes do sistema linear:

a11, a12, a13, a14, b1 = 18, 3, 2, 2,650
a21, a22, a23, a24, b2 = 3, 14, 2, 5,720
a31, a32, a33, a34, b3 = 2, 4, 16, 6,750
a41, a42, a43, a44, b4 = 2, 3, 6, 24,990

precisao = 0.0000001
max_iter = 100
max_iter_relax = 10000

# Verificação de divisão por zero na diagonal principal
if a11 == 0 or a22 == 0 or a33 == 0 or a44 == 0:
    raise ZeroDivisionError("Elemento nulo encontrado na diagonal principal.")

# Estimativas iniciais
x1, x2, x3, x4 = 0.0, 0.0, 0.0, 0.0
erro1_ant, erro2_ant, erro3_ant, erro4_ant = float("inf"), float("inf"), float("inf"), float("inf")
relaxamento = False

# 1. Tentativa com Método de Gauss-Seidel Padrão
for iteracao in range(1, max_iter + 1):
    # Novas estimativas (Gauss-Seidel usa os valores recém-calculados na mesma iteração)
    xI =  (b1 - a12 * x2 - a13 * x3 - a14*x4) / a11
    xII = (b2 - a21 * xI - a23 * x3 - a24*x4) / a22
    xIII= (b3 - a31 * xI - a32 * xII -a34*x4) / a33
    xIV=  (b4 - a41 * xI - a42 * xII -a43*x3) / a44

    erro1 = abs(xI - x1)
    erro2 = abs(xII - x2)
    erro3 = abs(xIII - x3)
    erro4 = abs(xIV - x4)

    # Critério de convergência
    if erro1 <= precisao and erro2 <= precisao and erro3 <= precisao and erro4 <= precisao:
        print(f"Gauss-Seidel padrão convergiu na iteração {iteracao}:")
        print(f"x1 = {xI:.5f}, x2 = {xII:.5f}, x3 = {xIII:.5f}, x4 = {xIV:.5f}")
        break

    # Critério de detecção de divergência

    x1, x2, x3, x4 = xI, xII, xIII, xIV
    erro1_ant, erro2_ant, erro3_ant, erro3_ant= erro1, erro2, erro3, erro4

