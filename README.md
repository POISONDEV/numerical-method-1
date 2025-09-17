# numerical-method-1
# 🧮✨ Numerical Methods GUI

A cute & practical GUI app for exploring **root-finding methods** in Numerical Analysis!  
Built with Python, Tkinter, and SymPy — mix of math logic 💡 and playful design 🎀.

---

## 📑 Table of Contents
- [📖 Overview](#-overview)
- [🌟 Features](#-features)
- [📂 Project Structure](#-project-structure)
- [⚡ Quickstart](#-quickstart)
- [📜 License](#-license)
- [🙏 Acknowledgements](#-acknowledgements)

---

## 📖 Overview
This project provides a **Graphical User Interface (GUI)** for solving nonlinear equations  
using popular **root-finding algorithms**:

- Bisection Method ✂️  
- False Position Method 🎯  
- Secant Method 🔗  
- Newton–Raphson Method ⚡  

You can input your equation (in terms of `x`), set parameters, and instantly see results in a **table** and an optional **plot** 📊.

Perfect for students learning numerical methods or anyone who loves math + code 💕

---

## 🌟 Features
- 🎨 **GUI Interface** with Tkinter (no command line stress!)
- 🧾 **Equation Parser** using SymPy (supports `2x`, `e`, `pi`, etc.)
- 📊 **Graph Plotting** with Matplotlib (roots + iterations shown)
- 🔢 **Multiple Algorithms** selectable from a dropdown menu
- 🪄 **Custom Precision** with epsilon exponent (`3` → `10^-3`)
- ✅ **Input Validation & Error Handling** (friendly messages)

---

## 📂 Project Structure
numerical_method-GUI.py # Main application file (Tkinter GUI + algorithms)

Main components inside:
- `parse_equation` → converts string input into SymPy & NumPy functions  
- Root-finding methods: `bisection`, `false_position`, `secant`, `newton_raphson`  
- `plot_graph` → visualization of function, inputs, iterations, and root  
- `run_method` → main controller that ties GUI input with algorithms  

---

## ⚡ Quickstart
### 1. Clone the repo
```bash
git clone https://github.com/your-username/numerical-methods-gui.git
cd numerical-methods-gui
```
### 2. Install dependencies
```bash
pip install numpy sympy matplotlib
```
### 3. Run the app
```bash
python numerical_method-GUI.py
```

### 4. Try it out 🎉

- Enter an equation like x^3 - x - 2

- Choose a method (e.g., Newton–Raphson)

- Set initial values & epsilon exponent (e.g., 3 → 0.001)

- Click Run and watch the table + graph 🪄

---

## 📜 License

This project is licensed under the MIT License.
Feel free to use, modify, and share 🌍.

---

## 🙏 Acknowledgements

- 💻 Python & Tkinter for GUI

- 📐 SymPy for symbolic math & parsing

- 📊 Matplotlib for visualization

- 📚 Numerical Analysis textbooks for algorithm references

- ☕ And coffee… because math + coding needs it!

---
