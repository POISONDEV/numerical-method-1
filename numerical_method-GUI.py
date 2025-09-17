import tkinter as tk
from tkinter import ttk, messagebox
import math
import numpy as np
import matplotlib.pyplot as plt
import sympy as sp
from sympy.parsing.sympy_parser import (
    parse_expr, standard_transformations,
    implicit_multiplication_application, convert_xor
)


# ฟังก์ชันแปลงสมการจากข้อความเป็นฟังก์ชัน
def parse_equation(equation_str: str):
    x = sp.symbols('x')

    # ให้ ^ = ** และรองรับคูณโดยนัย เช่น 2x, x(1-x)
    tfs = standard_transformations + (convert_xor, implicit_multiplication_application)

    # map ค่าคงที่ยอดฮิตเป็นของ sympy
    local = {'x': x, 'e': sp.E, 'E': sp.E, 'pi': sp.pi}

    expr = parse_expr(equation_str, local_dict=local, transformations=tfs, evaluate=True)

    # ฟังก์ชันแบบ numpy (ใช้วาดกราฟ/คำนวณได้)
    f_np = sp.lambdify(x, expr, 'numpy')
    fprime_np = sp.lambdify(x, sp.diff(expr, x), 'numpy')  # สำหรับ Newton

    return expr, f_np, fprime_np

def to_float(y):
    """
    บังคับให้ค่า y (อาจเป็น sympy Float, numpy scalar, หรือ ndarray ขนาด 1)
    กลายเป็น float ธรรมดาเสมอ เพื่อใช้กับเปรียบเทียบ >, < ได้ไม่หลอน
    """
    try:
        return float(np.array(y, dtype=np.float64).squeeze())
    except Exception:
        return float(y)

# ฟังก์ชันสำหรับการตรวจสอบค่า
def validate_input(value):
    try:
        float(value)  # ลองแปลงค่าที่กรอกเป็นตัวเลข
        return True
    except ValueError:
        return False

# Bisection Method ฟังก์ชัน
def bisection(a, b, tol=1e-6, max_iter=100, f=None):
    rows = []
    x = None
    for i in range(1, max_iter + 1):
        fa = to_float(f(a))
        fb = to_float(f(b))
        x = (a + b) / 2.0
        fx = to_float(f(x))
        rows.append((i, a, fa, b, fb, x, fx))
        if abs(fx) < tol or abs(b - a) < tol:
            break
        if fa * fx < 0:
            b = x
        else:
            a = x
    return rows, x

# False Position Method ฟังก์ชัน
def false_position(a, b, tol=1e-6, max_iter=100, f=None):
    rows = []
    x = None
    for i in range(1, max_iter + 1):
        fa = to_float(f(a)); fb = to_float(f(b))
        x = (a*fb - b*fa) / (fb - fa)
        fx = to_float(f(x))
        rows.append((i, a, fa, b, fb, x, fx))
        if abs(fx) < tol:
            break
        if fa * fx < 0:
            b = x
        else:
            a = x
    return rows, x


# Secant Method ฟังก์ชัน
def secant(x0, x1, tol=1e-6, max_iter=100, f=None):
    rows = []
    x2 = None
    for i in range(1, max_iter + 1):
        fx0 = to_float(f(x0)); fx1 = to_float(f(x1))
        if fx1 - fx0 == 0:
            break
        x2 = x1 - fx1 * (x1 - x0) / (fx1 - fx0)
        fx2 = to_float(f(x2))
        rows.append((i, x0, fx0, x1, fx1, x2, fx2))
        if abs(fx2) < tol:
            break
        x0, x1 = x1, x2
    return rows, x2

# Newton-Raphson Method ฟังก์ชัน
def newton_raphson(x0, tol=1e-6, max_iter=100, f=None, f_prime=None):
    rows = []
    x1 = None
    for i in range(1, max_iter + 1):
        fx  = to_float(f(x0))
        fpx = to_float(f_prime(x0))
        if fpx == 0:
            break
        x1 = x0 - fx / fpx
        rows.append((i, x0, fx, fpx, x1, to_float(f(x1))))
        if abs(to_float(f(x1))) < tol:
            break
        x0 = x1
    return rows, x1

# ฟังก์ชันที่ใช้ในการแสดงกราฟ
def plot_graph(rows, method, a=None, b=None, x0=None, x1=None, root=None, f=None):
    x_vals = np.linspace(-2, 3, 500)
    y_vals = [f(x) for x in x_vals]
    
    plt.figure(figsize=(10, 6))
    plt.plot(x_vals, y_vals, label='f(x)', linewidth=2)
    plt.axhline(0, color='gray', linestyle='--')
    
    if a is not None:
        plt.axvline(a, color='blue', linestyle='--', label='a')
    if b is not None:
        plt.axvline(b, color='red', linestyle='--', label='b')
    if x0 is not None and method in ["Secant Method", "Newton-Raphson Method"]:
        plt.axvline(x0, color='blue', linestyle='--', label='x0')
    if x1 is not None and method == "Secant Method":
        plt.axvline(x1, color='red', linestyle='--', label='x1')

    if root is not None:
        plt.scatter([root], [f(root)], color='green', s=100, label='Root')
    
    try:
        x_iter = [row[5] for row in rows]  # x_new
        y_iter = [f(x) for x in x_iter]
        plt.scatter(x_iter, y_iter, color='orange', s=40, label='Iterations')
    except:
        pass
    
    plt.title("Graph of f(x) with Inputs and Root")
    plt.xlabel("x")
    plt.ylabel("f(x)")
    plt.grid(True)
    plt.legend()
    plt.show()

# ฟังก์ชันหลักที่รับข้อมูลและคำนวณ
def run_method():
    try:
        # รับสมการ + สร้าง f และ f'
        equation_input = equation_entry.get().strip()
        expr, f, f_prime = parse_equation(equation_input)
        x_sym = sp.symbols('x')
        #expr = sp.sympify(equation_input)
        ##f_prime = sp.lambdify(x_sym, sp.diff(expr, x_sym), 'numpy')   

        # epsilon: ใส่ 3 -> 1e-3
        eps_str = epsilon_entry.get().strip()
        if eps_str == '' or not validate_input(eps_str):
            messagebox.showerror("Error", "กรุณากรอก epsilon เป็นเลข (เช่น 3 สำหรับ 10^-3)")
            return
        epsilon = 10 ** (-int(float(eps_str)))  # รองรับพิมพ์ 3 หรือ 3.0

        # รับค่าจากช่องต่าง ๆ (ยังไม่แปลงเป็น float)
        a_str = entry_a.get().strip()
        b_str = entry_b.get().strip()
        x0_str = entry_x0.get().strip()
        x1_str = entry_x1.get().strip()

        method = method_var.get()

        required = {
            "Bisection Method": ["a", "b"],
            "False Position Method": ["a", "b"],
            "Secant Method": ["x0", "x1"],
            "Newton-Raphson Method": ["x0"]
        }
        inputs = {"a": a_str, "b": b_str, "x0": x0_str, "x1": x1_str}
        need = required[method]

        # ถ้ามีค่าที่ "ไม่ได้ใช้" แต่ดันกรอกมา -> เตือนและหยุด
        unused_filled = [k for k in inputs if k not in need and inputs[k] != '']
        if unused_filled:
            messagebox.showwarning(
                "Invalid Input",
                f"ช่อง {', '.join(unused_filled)} ไม่ถูกใช้ในวิธี {method}\n\n"
                "กรุณาลบค่าที่ไม่จำเป็นออกก่อน"
            )
            return

        # ตรวจเฉพาะช่องที่ต้องใช้ว่าพิมพ์เป็นตัวเลข
        for k in need:
            if inputs[k] == '' or not validate_input(inputs[k]):
                messagebox.showerror("Error", f"กรุณากรอก {k} เป็นตัวเลขสำหรับ {method}")
                return

        # แปลงเฉพาะที่ต้องใช้
        a = float(a_str) if "a" in need else None
        b = float(b_str) if "b" in need else None
        x0 = float(x0_str) if "x0" in need else None
        x1 = float(x1_str) if "x1" in need else None

        # เช็ก sign-change สำหรับ Bisection/False Position
        if method in ["Bisection Method", "False Position Method"]:
            if to_float(f(a)) * to_float(f(b)) > 0:
                messagebox.showerror("Error",
                    "f(a) และ f(b) ต้องมีเครื่องหมายต่างกัน (Intermediate Value Theorem)")
                return


        # เรียกวิธีที่เลือก
        rows, root = [], None
        if method == "Bisection Method":
            rows, root = bisection(a, b, tol=epsilon, f=f)
        elif method == "False Position Method":
            rows, root = false_position(a, b, tol=epsilon, f=f)
        elif method == "Secant Method":
            rows, root = secant(x0, x1, tol=epsilon, f=f)
        elif method == "Newton-Raphson Method":
            rows, root = newton_raphson(x0, tol=epsilon, f=f, f_prime=f_prime)


        # เติมตาราง
        for i in tree.get_children():
            tree.delete(i)
        for row in rows:
            tree.insert("", "end", values=[f"{v:.6f}" if isinstance(v, float) else v for v in row])

        messagebox.showinfo("Result", f"Root ≈ {root:.6f}")

        # แสดงกราฟถ้าติ๊ก
        if plot_var.get():
            plot_graph(rows, method, a=a, b=b, x0=x0, x1=x1, root=root, f=f)

    except Exception as e:
        messagebox.showerror("Error", str(e))

# สร้างหน้าต่าง GUI
root = tk.Tk()
root.title("Root Finding Methods GUI")

method_var = tk.StringVar()
plot_var = tk.BooleanVar()

# เมนูเลือก method
ttk.Label(root, text="Select Method:").grid(row=0, column=0, sticky="w")
methods = ["Bisection Method", "False Position Method", "Secant Method", "Newton-Raphson Method"]
tt = ttk.Combobox(root, values=methods, textvariable=method_var, state="readonly")
tt.grid(row=0, column=1)
method_var.set(methods[0])

# ช่องกรอก input
entry_a = ttk.Entry(root)
entry_b = ttk.Entry(root)
entry_x0 = ttk.Entry(root)
entry_x1 = ttk.Entry(root)

labels = ["a:", "b:", "x0:", "x1:"]
entries = [entry_a, entry_b, entry_x0, entry_x1]
for i, (label, entry) in enumerate(zip(labels, entries), start=1):
    ttk.Label(root, text=label).grid(row=i, column=0)
    entry.grid(row=i, column=1)

# ช่องกรอกสมการ
equation_label = ttk.Label(root, text="Enter equation (in terms of x):")
equation_label.grid(row=5, column=0, padx=10, pady=10)
equation_entry = ttk.Entry(root, width=30)
equation_entry.grid(row=5, column=1, padx=10, pady=10)

# ช่องกรอก epsilon
epsilon_label = ttk.Label(root, text="Enter epsilon exponent (e.g., 3 for 10^-3):")
epsilon_label.grid(row=6, column=0, padx=10, pady=10)
epsilon_entry = ttk.Entry(root, width=30)
epsilon_entry.grid(row=6, column=1, padx=10, pady=10)

# ช่องเลือกกราฟ
plot_checkbox = ttk.Checkbutton(root, text="Show Graph", variable=plot_var)
plot_checkbox.grid(row=7, column=0, columnspan=2)

# ปุ่ม Run
ttk.Button(root, text="Run", command=run_method).grid(row=8, column=0, columnspan=2, pady=10)

# ตารางแสดงผล
cols = ("i", "a/x0", "f(a/x0)", "b/x1", "f(b/x1)", "x_new", "f(x_new)")
tree = ttk.Treeview(root, columns=cols, show="headings")
for col in cols:
    tree.heading(col, text=col)
    tree.column(col, width=100)
tree.grid(row=9, column=0, columnspan=2)

root.mainloop()
# =============================