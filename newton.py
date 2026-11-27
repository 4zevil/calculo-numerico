import math

def funcao(x):
    return 4 + x * math.cos(x)

def derivada(x):
    return math.cos(x) - x * math.sin(x)

def metodo_newton_raphson(f, df, x0, precisao=1e-5, max_iter=100):
    iteracao = 0
    while iteracao < max_iter:
        fx = f(x0)
        if abs(fx) <= precisao:
            return x0, iteracao, True

        dfx = df(x0)
        if abs(dfx) < 1e-12:
            print("Erro: Derivada muito próxima de zero. O método não pode prosseguir.")
            return x0, iteracao, False

        x0 = x0 - fx / dfx
        iteracao += 1

    return x0, iteracao, abs(f(x0)) <= precisao

precisao = 1e-5



# 1ª Raiz
r1, it1, conv1 = metodo_newton_raphson(funcao, derivada, 8.0, precisao)
if conv1:
    print(f"\n[Abertura] 1ª Raiz:")
    print(f"  Senha (5 casas): {r1:.5f}")
    print(f"  Valor exato:     {r1:.8f}")
    print(f"  f(x):            {funcao(r1):.2e}")
    print(f"  Iterações:       {it1}")
else:
    print("Não convergiu para a 1ª raiz.")

# 2ª Raiz 
r2, it2, conv2 = metodo_newton_raphson(funcao, derivada, 11.0, precisao)
if conv2:
    print(f"\n[Fechamento] 2ª Raiz:")
    print(f"  Senha (5 casas): {r2:.5f}")
    print(f"  Valor exato:     {r2:.8f}")
    print(f"  f(x):            {funcao(r2):.2e}")
    print(f"  Iterações:       {it2}")
else:
    print("Não convergiu para a 2ª raiz.")
