from root_finding import RootFindingProblem

def f(x):
    return x**3 - x - 1

def df(x):
    return 3*x**2 - 1

p = RootFindingProblem(f, df)

print("Newton:", p.solve("newton", x0=1.5))
print("Bisection:", p.solve("bisection", a=1, b=2))