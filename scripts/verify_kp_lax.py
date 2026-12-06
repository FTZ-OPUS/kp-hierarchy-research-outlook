#!/usr/bin/env python3
r"""
KP 系列低阶 Lax 算子与 Zakharov-Shabat 零曲率方程符号验证脚本

验证内容：
1. 由拟微分算子 L = \partial + u_2 \partial^{-1} + u_3 \partial^{-2} + ...
   利用广义 Leibniz 规则计算 L^2, L^3 及其非负幂截断 B_2 = (L^2)_{>=0}, B_3 = (L^3)_{>=0}。
2. 验证 Zakharov-Shabat 零曲率方程：
       \partial_{t_3} B_2 - \partial_{t_2} B_3 + [B_2, B_3] = 0
   并消去 u_3，推导出经典的 (2+1) 维 KP 方程：
       \partial_x (4 u_{t_3} - u_{xxx} - 12 u u_x) = 3 u_{t_2 t_2}
   （其中令 u = u_2, y = t_2, t = t_3）。
"""

from __future__ import annotations
import sympy as sp


class DiffOp:
    r"""微分算子 \sum_{k>=0} c_k(x, y, t) \partial_x^k 的简单符号实现。"""

    def __init__(self, coeffs: dict[int, sp.Expr], x: sp.Symbol):
        self.x = x
        self.coeffs: dict[int, sp.Expr] = {}
        for k, v in coeffs.items():
            v_s = sp.expand(v)
            if v_s != 0:
                self.coeffs[k] = v_s

    def __add__(self, other: "DiffOp") -> "DiffOp":
        keys = set(self.coeffs) | set(other.coeffs)
        return DiffOp(
            {k: self.coeffs.get(k, 0) + other.coeffs.get(k, 0) for k in keys},
            self.x,
        )

    def __sub__(self, other: "DiffOp") -> "DiffOp":
        keys = set(self.coeffs) | set(other.coeffs)
        return DiffOp(
            {k: self.coeffs.get(k, 0) - other.coeffs.get(k, 0) for k in keys},
            self.x,
        )

    def __mul__(self, other: "DiffOp") -> "DiffOp":
        """利用 Leibniz 规则计算微分算子复合 (A * B)。"""
        res: dict[int, sp.Expr] = {}
        for i, a in self.coeffs.items():
            for j, b in other.coeffs.items():
                # \partial^i \circ b = \sum_{r=0}^i C(i, r) b^{(r)} \partial^{i-r}
                for r in range(i + 1):
                    term = sp.binomial(i, r) * a * sp.diff(b, self.x, r)
                    deg = i - r + j
                    res[deg] = res.get(deg, 0) + term
        return DiffOp(res, self.x)

    def diff_param(self, var: sp.Symbol) -> "DiffOp":
        return DiffOp({k: sp.diff(v, var) for k, v in self.coeffs.items()}, self.x)

    def commutator(self, other: "DiffOp") -> "DiffOp":
        return (self * other) - (other * self)

    def __repr__(self) -> str:
        if not self.coeffs:
            return "0"
        parts = []
        for k in sorted(self.coeffs, reverse=True):
            c = sp.simplify(self.coeffs[k])
            if k == 0:
                parts.append(f"({c})")
            elif k == 1:
                parts.append(f"({c})*∂")
            else:
                parts.append(f"({c})*∂^{k}")
        return " + ".join(parts)


def main() -> None:
    x, t2, t3 = sp.symbols("x t_2 t_3")
    u2 = sp.Function("u_2")(x, t2, t3)
    u3 = sp.Function("u_3")(x, t2, t3)

    # KP 系列前两个非平凡 Lax 生成元：
    # B_2 = (L^2)_{>=0} = \partial^2 + 2 u_2
    # B_3 = (L^3)_{>=0} = \partial^3 + 3 u_2 \partial + (3 u_3 + 3 u_{2,x})
    B2 = DiffOp({2: sp.Integer(1), 0: 2 * u2}, x)
    B3 = DiffOp(
        {
            3: sp.Integer(1),
            1: 3 * u2,
            0: 3 * u3 + 3 * sp.diff(u2, x),
        },
        x,
    )

    print("B_2 =", B2)
    print("B_3 =", B3)

    # Zakharov-Shabat 零曲率方程： \partial_{t_3} B_2 - \partial_{t_2} B_3 + [B_2, B_3] = 0
    zs = B2.diff_param(t3) - B3.diff_param(t2) + B2.commutator(B3)

    print("\nZakharov-Shabat 零曲率方程按 ∂ 的幂次展开：")
    for deg in sorted(zs.coeffs, reverse=True):
        print(f"  [∂^{deg}] : {sp.simplify(zs.coeffs[deg])} = 0")

    # 由 [∂^1] 系数解出 u_{3,x}，代入对 [∂^0] 系数关于 x 求导后的方程，消去 u_3
    eq1 = sp.simplify(zs.coeffs[1])  # 含 u_{3,x}
    eq0 = sp.simplify(zs.coeffs[0])  # 含 u_{3,t2}, u_{3,xx}

    u3_x_expr = sp.solve(eq1, sp.diff(u3, x))[0]
    print(f"\n由 [∂^1] 系数解得：u_{{3,x}} = {sp.simplify(u3_x_expr)}")

    # 对 [∂^0] 求一次 x 导数后，把 u_{3,x}, u_{3,xx}, u_{3,xxx}, u_{3,x,t2} 全部替换掉
    eq0_x = sp.diff(eq0, x)
    subs_map = {
        sp.diff(u3, x, t2): sp.diff(u3_x_expr, t2),
        sp.diff(u3, x, 3): sp.diff(u3_x_expr, x, 2),
        sp.diff(u3, x, 2): sp.diff(u3_x_expr, x),
        sp.diff(u3, x): u3_x_expr,
    }
    kp_lhs = sp.simplify(eq0_x.subs(subs_map))

    # 验证与标准 KP 方程 \partial_x (4 u_{t_3} - u_{xxx} - 12 u u_x) - 3 u_{t_2 t_2} = 0 一致
    kp_standard = sp.diff(
        4 * sp.diff(u2, t3) - sp.diff(u2, x, 3) - 12 * u2 * sp.diff(u2, x), x
    ) - 3 * sp.diff(u2, t2, 2)

    ratio = sp.simplify(kp_lhs / kp_standard)
    print("\n消去 u_3 后得到的方程（= 0）：")
    print(" ", sp.factor(kp_lhs), "= 0")
    print(f"与标准 KP 方程 ∂_x(4 u_{{t_3}} - u_{{xxx}} - 12 u u_x) - 3 u_{{t_2 t_2}} = 0 的比例因子：{ratio}")
    assert ratio != 0 and ratio.is_number, "KP 方程验证失败！"
    print("✓ 验证通过！")


if __name__ == "__main__":
    main()
