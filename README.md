# Root Finding Problem – Numerical Root Finding Toolbox

## Project Description

This project implements a Python toolbox for solving nonlinear equations of the form:

\[
f(x) = 0
\]

using several classical numerical methods. The toolbox is implemented as a Python class called `RootFindingProblem`, which allows users to solve equations using different algorithms through a single interface.

The goal of this project is to demonstrate the implementation of numerical root-finding techniques without using external root solver libraries.

---

## Implemented Methods

The following numerical methods are implemented:

1. **Bisection Method**
2. **Fixed-Point Iteration**
3. **Newton’s Method**
4. **Secant Method**
5. **False Position Method (Regula Falsi)**
6. **Steffensen Method**
7. **Müller’s Method** (supports complex roots)

Additionally:

- **Horner’s Method** is implemented for efficient polynomial evaluation.

---

## Class Structure

The main class implemented is:

```python
class RootFindingProblem
```

## Constructor
```
RootFindingProblem(f=None, df=None, g=None)
```

Parameters:
	•	f(x) : the function whose root we want to find
	•	df(x) : derivative of f(x) (required for Newton’s method)
	•	g(x) : function used for fixed-point iteration

Not all methods require all parameters.

## Solver Interface

The class provides one public method for solving equations:

```
solve(method, **kwargs)
```
The method argument specifies which numerical method will be used.

```
p.solve("bisection", a=0, b=1)
p.solve("newton", x0=0.5)
p.solve("secant", x0=0, x1=1)
```

Each method requires different parameters depending on the algorithm.

## Project File Structure
NUM_mini_project_1/
│
├── root_finding.py
├── examples.py
└── README.md

root_finding.py

Contains the implementation of the RootFindingProblem class and all numerical algorithms.

examples.py

Contains example problems demonstrating the use of each implemented method.

README.md

## Documentation describing the project and how to run it.

Running the Examples

To run the examples, open a terminal in the project directory and run:

```
python examples.py
```

Make sure your Python environment is activated if you are using a virtual environment.

## Example usage
```
from root_finding import RootFindingProblem

def f(x):
    return x**3 - x - 1

def df(x):
    return 3*x**2 - 1

p = RootFindingProblem(f, df)

print("Newton:", p.solve("newton", x0=1.5))
print("Bisection:", p.solve("bisection", a=1, b=2))
print("Secant:", p.solve("secant", x0=1, x1=2))
print("False Position:", p.solve("false_position", a=1, b=2))
```

Notes
	•	All algorithms were implemented manually using standard Python.
	•	No external root-finding libraries were used.
	•	The cmath module is used to support complex numbers in Müller’s method.

## Author

Soline Song  
Year 3 Engineering Student  
Institute of Technology of Cambodia  
Numerical Analysis – Mini Project 1  
2026