
import math


def funcao(x):
    return math.sqrt((9.81 * 68.1) / 0.25) * math.tanh(math.sqrt((9.81 * 0.25) / 68.1) * x)


limite_inferior = 0
limite_superior = 10



def trapezios(f, a, b, n):

    h = (b - a) / n
    soma = (f(a) + f(b)) / 2

    for i in range(1, n):
        x = a + i * h
        soma += f(x)
    return h*soma




def simpson(f, a, b, n):

    if n % 2 != 0:
        print("Insira um número par")
        return 0

    h = (b - a) / n
    soma = f(a) + f(b)

    for i in range(1, n):
        x = a + i * h

        if i % 2 == 0:
            soma += 2 * f(x)
        else:
            soma += 4 * f(x)

    return (h / 3) * soma


# Cálculos utilizando 2 subintervalos
print("2 Subintervalos")

resultado_trap = trapezios(funcao, limite_inferior, limite_superior, 2)
resultado_simpson = simpson(funcao, limite_inferior, limite_superior, 2)

print(f"Trapézios: {resultado_trap:.6f} m")
print(f"Simpson: {resultado_simpson:.6f} m")


# Cálculos utilizando 10 subintervalos
print("10 subintervalos")

resultado_trap = trapezios(funcao, limite_inferior, limite_superior, 10)
resultado_simpson = simpson(funcao, limite_inferior, limite_superior, 10)

print(f"Trapézios: {resultado_trap:.6f} m")
print(f"Simpson: {resultado_simpson:.6f} m")
