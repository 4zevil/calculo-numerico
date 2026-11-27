import math

def funcao(x):
    return 4 + x * math.cos(x)

def metodo_bisseccao(f, a, b, precisao=1e-5, max_iter=100):
    fa = f(a)
    fb = f(b)

    if fa * fb > 0:
        print(f"Erro: Não há garantia de raiz no intervalo [{a}, {b}] (f(a)={fa:.4f}, f(b)={fb:.4f}).")
        return None, 0

    iteracao = 0
    while (b - a) > precisao and iteracao < max_iter:
        iteracao += 1
        m = (a + b) / 2.0
        fm = f(m)

        if abs(fm) <= precisao or fm == 0:
            return m, iteracao

        if fa * fm > 0:
            a = m
            fa = fm
        else:
            b = m
            fb = fm

    m = (a + b) / 2.0
    return m, iteracao

precisao = 1e-5



# 1ª Raiz 
r1, it1 = metodo_bisseccao(funcao, 8.0, 9.0, precisao)
if r1 is not None:
    print(f"\n[Abertura] 1ª Raiz:")
    print(f"  Senha (5 casas): {r1:.5f}")
    print(f"  Valor exato:     {r1:.8f}")
    print(f"  f(x):            {funcao(r1):.2e}")
    print(f"  Iterações:       {it1}")

# 2ª Raiz 
r2, it2 = metodo_bisseccao(funcao, 10.0, 11.0, precisao)
if r2 is not None:
    print(f"\n[Fechamento] 2ª Raiz:")
    print(f"  Senha (5 casas): {r2:.5f}")
    print(f"  Valor exato:     {r2:.8f}")
    print(f"  f(x):            {funcao(r2):.2e}")
    print(f"  Iterações:       {it2}")