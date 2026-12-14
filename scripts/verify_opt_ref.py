import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds, minimize


def main() -> None:
    # 1. LP: min -3x - 2y s.t. x + y <= 4, 2x + y <= 5, x,y >= 0
    res_lp = linprog(
        c=[-3.0, -2.0],
        A_ub=[[1.0, 1.0], [2.0, 1.0]],
        b_ub=[4.0, 5.0],
        bounds=[(0, None), (0, None)],
        method="highs",
    )
    assert res_lp.success
    print(f"LP obj={res_lp.fun:.10f} x={res_lp.x.tolist()}")
    assert abs(res_lp.fun - (-9.0)) < 1e-8
    assert abs(res_lp.x[0] - 1.0) < 1e-8 and abs(res_lp.x[1] - 3.0) < 1e-8

    # 2. MIP: max 5x + 4y (min -5x - 4y) s.t. x + y <= 4, 2x + y <= 5, x,y in Z>=0
    # Wait: let's make a fractional LP relaxation MIP!
    # min -5x - 4y s.t. 2x + 3y <= 12, 2x + y <= 8, x,y in Z>=0 -> x=3, y=2 -> obj=-23
    # Fractional LP relaxation: min -x - 2y s.t. 2x + 2y <= 5, x <= 2, y <= 2, x,y in Z>=0
    # LP optimum at x=0.5, y=2 -> obj=-4.5; MIP optimum at x=0, y=2 -> obj=-4.0 (or x=1,y=1 -> -3)
    res_mip = milp(
        c=np.array([-1.0, -2.0]),
        integrality=np.array([1, 1]),
        bounds=Bounds(lb=[0.0, 0.0], ub=[2.0, 2.0]),
        constraints=LinearConstraint(np.array([[2.0, 2.0]]), -np.inf, np.array([5.0])),
    )
    assert res_mip.success
    print(f"MIP obj={res_mip.fun:.10f} x={res_mip.x.tolist()}")
    assert abs(res_mip.fun - (-4.0)) < 1e-8

    # 3. NLP: Rosenbrock min (1 - x)^2 + 100*(y - x^2)^2 from (-1.2, 1.0)
    def rosen(v):
        x, y = v[0], v[1]
        return (1.0 - x) ** 2 + 100.0 * (y - x**2) ** 2

    def rosen_grad(v):
        x, y = v[0], v[1]
        return np.array([-2.0 * (1.0 - x) - 400.0 * x * (y - x**2), 200.0 * (y - x**2)])

    res_nlp = minimize(rosen, x0=np.array([-1.2, 1.0]), jac=rosen_grad, method="BFGS", tol=1e-9)
    assert res_nlp.success
    print(f"NLP obj={res_nlp.fun:.10e} x={res_nlp.x.tolist()}")
    assert res_nlp.fun < 1e-8
    print("verify_opt_ref OK")


if __name__ == "__main__":
    main()
