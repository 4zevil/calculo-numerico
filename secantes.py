import math

def funcao(x):
    return -40 + (9.8*110*(1-2.7182818**(-7*(x/110))))/x

def metodo_secantes(f, x0, x1, precisao=1e-6, max_iter=100):
    iteracao = 0
    f0 = f(x0)
    f1 = f(x1)

    while iteracao < max_iter:
        if abs(f1) <= precisao:
            return x1, iteracao, True

        delta_f = f1 - f0
        if abs(delta_f) < 1e-12:
            print("Erro: Divisão por zero (f(x1) - f(x0) muito próximo de zero).")
            return x1, iteracao, False

        x2 = x1 - f1 * (x1 - x0) / delta_f
        x0, f0 = x1, f1
        x1 = x2
        f1 = f(x1)
        iteracao += 1

    return x1, iteracao, abs(f1) <= precisao

precisao = 1e-5



# 1ª Raiz 
r1, it1, conv1 = metodo_secantes(funcao, 18.0, 19.0, precisao)
if conv1:
    print(f"\n[Abertura] 1ª Raiz:")
    print(f"  Senha (5 casas): {r1:.5f}")
    print(f"  Valor exato:     {r1:.8f}")
    print(f"  f(x):            {funcao(r1):.2e}")
    print(f"  Iterações:       {it1}")
else:
    print("Não convergiu para a 1ª raiz.")

