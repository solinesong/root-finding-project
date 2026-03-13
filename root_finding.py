import cmath


class RootFindingProblem:

    def __init__(self, f=None, df=None, g=None):
        self.f = f
        self.df = df
        self.g = g

    # ---------------------------------
    # Public solver interface
    # ---------------------------------
    def solve(self, method, **kwargs):

        if method == "bisection":
            return self._bisection(**kwargs)

        elif method == "fixed_point":
            return self._fixed_point(**kwargs)

        elif method == "newton":
            return self._newton(**kwargs)

        elif method == "secant":
            return self._secant(**kwargs)

        elif method == "false_position":
            return self._false_position(**kwargs)

        elif method == "steffensen":
            return self._steffensen(**kwargs)

        elif method == "muller":
            return self._muller(**kwargs)

        else:
            raise ValueError("Unknown method")

    # ---------------------------------
    # Bisection Method
    # ---------------------------------
    def _bisection(self, a, b, tol=1e-10, max_iter=100):

        if self.f is None:
            raise ValueError("Function f(x) is not provided")

        if self.f(a) * self.f(b) > 0:
            raise ValueError("Invalid interval: f(a) and f(b) must have opposite signs")

        for _ in range(max_iter):

            c = (a + b) / 2

            if abs(self.f(c)) < tol or abs(b - a) < tol:
                return c

            if self.f(a) * self.f(c) < 0:
                b = c
            else:
                a = c

        raise RuntimeError("Bisection method did not converge")

    # ---------------------------------
    # Fixed Point Iteration
    # ---------------------------------
    def _fixed_point(self, x0, tol=1e-10, max_iter=100):

        if self.g is None:
            raise ValueError("Fixed-point function g(x) not provided")

        x = x0

        for _ in range(max_iter):

            x_new = self.g(x)

            if abs(x_new - x) < tol:
                return x_new

            x = x_new

        raise RuntimeError("Fixed-point method did not converge")

    # ---------------------------------
    # Newton Method
    # ---------------------------------
    def _newton(self, x0, tol=1e-10, max_iter=100):

        if self.f is None:
            raise ValueError("Function f(x) is not provided")

        if self.df is None:
            raise ValueError("Derivative df(x) required for Newton method")

        x = x0

        for _ in range(max_iter):

            fx = self.f(x)
            dfx = self.df(x)

            if dfx == 0:
                raise ZeroDivisionError("Derivative became zero during Newton iteration")

            x_new = x - fx / dfx

            if abs(x_new - x) < tol:
                return x_new

            x = x_new

        raise RuntimeError("Newton method did not converge")

    # ---------------------------------
    # Secant Method
    # ---------------------------------
    def _secant(self, x0, x1, tol=1e-10, max_iter=100):

        if self.f is None:
            raise ValueError("Function f(x) is not provided")

        for _ in range(max_iter):

            f0 = self.f(x0)
            f1 = self.f(x1)

            if (f1 - f0) == 0:
                raise ZeroDivisionError("Division by zero in Secant method")

            x2 = x1 - f1 * (x1 - x0) / (f1 - f0)

            if abs(x2 - x1) < tol:
                return x2

            x0 = x1
            x1 = x2

        raise RuntimeError("Secant method did not converge")

    # ---------------------------------
    # False Position Method
    # ---------------------------------
    def _false_position(self, a, b, tol=1e-10, max_iter=100):

        if self.f is None:
            raise ValueError("Function f(x) is not provided")

        if self.f(a) * self.f(b) > 0:
            raise ValueError("Invalid interval for False Position")

        for _ in range(max_iter):

            fa = self.f(a)
            fb = self.f(b)

            c = b - fb * (b - a) / (fb - fa)

            if abs(self.f(c)) < tol:
                return c

            if fa * self.f(c) < 0:
                b = c
            else:
                a = c

        raise RuntimeError("False Position method did not converge")

    # ---------------------------------
    # Horner Method (Polynomial Evaluation)
    # ---------------------------------
    def _horner(self, coeffs, x):

        result = coeffs[0]

        for c in coeffs[1:]:
            result = result * x + c

        return result

    # ---------------------------------
    # Muller Method (Complex roots)
    # ---------------------------------
    def _muller(self, x0, x1, x2, tol=1e-10, max_iter=100):

        if self.f is None:
            raise ValueError("Function f(x) is not provided")

        for _ in range(max_iter):

            f0 = self.f(x0)
            f1 = self.f(x1)
            f2 = self.f(x2)

            h1 = x1 - x0
            h2 = x2 - x1

            d1 = (f1 - f0) / h1
            d2 = (f2 - f1) / h2

            a = (d2 - d1) / (h2 + h1)
            b = a * h2 + d2
            c = f2

            D = cmath.sqrt(b * b - 4 * a * c)

            if abs(b + D) > abs(b - D):
                E = b + D
            else:
                E = b - D

            if E == 0:
                raise ZeroDivisionError("Division by zero in Muller method")

            h = -2 * c / E
            x3 = x2 + h

            if abs(h) < tol:
                return x3

            x0 = x1
            x1 = x2
            x2 = x3

        raise RuntimeError("Muller method did not converge")