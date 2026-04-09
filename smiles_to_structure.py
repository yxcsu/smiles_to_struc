"""
SMILES to Structure Viewer
===========================
描述: 一个基于 tkinter 和 RDKit 的 GUI 应用程序，用于将 SMILES 字符串转换为分子结构图。
      使用虚拟滚动技术，支持显示任意数量的分子（不受 tkinter 32K 像素限制）。
输入: 多个以逗号分隔的 SMILES 字符串
输出: 在界面中显示对应的分子结构图，每行最多5个，支持滚动浏览
用法: 在 smartpfas conda 环境下运行 python smiles_to_structure.py
"""

import tkinter as tk
from tkinter import ttk, messagebox, filedialog
from rdkit import Chem
from rdkit.Chem import Draw, Descriptors, AllChem
from PIL import Image, ImageTk, ImageDraw, ImageFont
import re
import io
import os
import math
import numpy as np

try:
    import matplotlib
    matplotlib.use("TkAgg")
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
    MATPLOTLIB_AVAILABLE = True
except ImportError:
    MATPLOTLIB_AVAILABLE = False


class MassSpecPlotter(tk.Toplevel):
    """单独的质谱图绘制窗口"""
    def __init__(self, master=None):
        super().__init__(master)
        self.title("Mass Spectrum Plotter  |  质谱图绘制工具")
        self.geometry("1000x700")
        self.minsize(800, 500)
        self.configure(bg="#ffffff")
        
        try:
            icon_path = os.path.join(os.path.dirname(__file__), "icon.png")
            if os.path.exists(icon_path):
                icon_img = tk.PhotoImage(file=icon_path)
                self.iconphoto(True, icon_img)
        except Exception:
            pass

        self.title_var = tk.StringVar(value="")
        self.xlabel_var = tk.StringVar(value="m/z")
        self.ylabel_var = tk.StringVar(value="Relative Abundance")
        self.line_color_var = tk.StringVar(value="black")
        self.line_width_var = tk.DoubleVar(value=1.5)
        self.show_xticks_var = tk.BooleanVar(value=True)
        self.show_yticks_var = tk.BooleanVar(value=True)
        
        self.fig = Figure(figsize=(6, 4), dpi=100)
        self.ax = self.fig.add_subplot(111)
        
        self._build_ui()
        
    def _build_ui(self):
        left_frame = tk.Frame(self, bg="#ffffff", width=300)
        left_frame.pack(side="left", fill="y", padx=16, pady=16)
        
        right_frame = tk.Frame(self, bg="#f0f2f5")
        right_frame.pack(side="right", fill="both", expand=True)

        ttk.Label(left_frame, text="数据输入 (m/z 和 强度):", 
                  background="#ffffff", font=("Segoe UI", 10, "bold")).pack(anchor="w", pady=(0, 4))
                  
        self.text_area = tk.Text(left_frame, width=35, height=15, font=("Consolas", 10),
                                 bg="#f8f9fa", relief="flat", highlightthickness=1,
                                 highlightcolor="#1a73e8", highlightbackground="#dadce0")
        self.text_area.pack(fill="both", expand=True, pady=(0, 12))
        
        settings_frame = tk.Frame(left_frame, bg="#ffffff")
        settings_frame.pack(fill="x")
        
        def add_setting(parent, label, var):
            f = tk.Frame(parent, bg="#ffffff")
            f.pack(fill="x", pady=4)
            ttk.Label(f, text=label, background="#ffffff", width=10).pack(side="left")
            entry = ttk.Entry(f, textvariable=var)
            entry.pack(side="left", fill="x", expand=True)
            return entry
            
        add_setting(settings_frame, "图表标题:", self.title_var)
        add_setting(settings_frame, "X 轴标签:", self.xlabel_var)
        add_setting(settings_frame, "Y 轴标签:", self.ylabel_var)
        add_setting(settings_frame, "线条颜色:", self.line_color_var)
        
        cb_frame = tk.Frame(settings_frame, bg="#ffffff")
        cb_frame.pack(fill="x", pady=4)
        tk.Checkbutton(cb_frame, text="显示 X 轴数字", variable=self.show_xticks_var, bg="#ffffff", activebackground="#ffffff").pack(side="left", padx=(0, 10))
        tk.Checkbutton(cb_frame, text="显示 Y 轴数字", variable=self.show_yticks_var, bg="#ffffff", activebackground="#ffffff").pack(side="left")
        
        btn_frame = tk.Frame(left_frame, bg="#ffffff")
        btn_frame.pack(fill="x", pady=16)
        
        def make_btn(parent, text, command, bg, hover):
            btn = tk.Button(parent, text=text, command=command,
                            font=("Segoe UI", 10, "bold"),
                            bg=bg, fg="white", activebackground=hover,
                            activeforeground="white",
                            relief="flat", bd=0, padx=12, pady=6,
                            cursor="hand2")
            btn.bind("<Enter>", lambda e, h=hover: btn.configure(bg=h))
            btn.bind("<Leave>", lambda e, b=bg: btn.configure(bg=b))
            return btn
            
        make_btn(btn_frame, "📈 绘制", self._on_plot, "#1a73e8", "#1765cc").pack(side="left", fill="x", expand=True, padx=(0, 4))
        make_btn(btn_frame, "📥 导出", self._on_export, "#34a853", "#2d9248").pack(side="left", fill="x", expand=True, padx=(4, 4))
        make_btn(btn_frame, "📋 示例", self._on_example, "#2d6a4f", "#1b4332").pack(side="left", fill="x", expand=True, padx=(4, 0))
        
        self.canvas = FigureCanvasTkAgg(self.fig, master=right_frame)
        self.canvas.draw()
        try:
            toolbar = NavigationToolbar2Tk(self.canvas, right_frame)
            toolbar.update()
            toolbar.pack(side="bottom", fill="x")
        except Exception:
            pass
        self.canvas.get_tk_widget().pack(side="top", fill="both", expand=True)

    def _on_example(self):
        example_data = '''65.9987 0.019019
67.0191 0.033933
68.9959 0.216616
69.0148 0.098998
73.9975 0.090890
75.0053 0.025025
88.0005 0.006506
92.9958 0.006306
95.0114 0.006606
97.0096 0.029229
101.9923 0.018418
117.0158 0.041441
121.9986 0.008108
150.0047 1.0 
165.0281 0.024924'''
        self.text_area.delete("1.0", "end")
        self.text_area.insert("1.0", example_data)
        
    def _on_plot(self):
        raw_data = self.text_area.get("1.0", "end").strip()
        if not raw_data:
            messagebox.showwarning("提示", "请输入质谱数据！")
            return
            
        mz_list = []
        intensity_list = []
        import re
        for line in raw_data.splitlines():
            line = line.strip()
            if not line: continue
            
            # 使用正确的正则表达式按逗号、空格或分号拆分
            parts = re.split(r'[,\s;]+', line)
            
            if len(parts) >= 2:
                try:
                    mz = float(parts[0])
                    intensity = float(parts[1])
                    mz_list.append(mz)
                    intensity_list.append(intensity)
                except ValueError:
                    pass
                    
        if not mz_list:
            messagebox.showwarning("提示", "未解析到有效数据，请检查输入格式（需为两列数字）！")
            return
            
        self.ax.clear()
        
        color = self.line_color_var.get() or "black"
        try:
            self.ax.vlines(mz_list, 0, intensity_list, colors=color, linewidth=self.line_width_var.get())
        except Exception as e:
            messagebox.showerror("绘图错误", f"错误的颜色或参数配置：{e}")
            return
            
        if self.title_var.get().strip():
            self.ax.set_title(self.title_var.get())
        if self.xlabel_var.get().strip():
            self.ax.set_xlabel(self.xlabel_var.get())
        if self.ylabel_var.get().strip():
            self.ax.set_ylabel(self.ylabel_var.get())
            
        self.ax.set_ylim(bottom=0)
        self.ax.spines['top'].set_visible(False)
        self.ax.spines['right'].set_visible(False)
        
        # 应用刻度显示设置
        if not self.show_xticks_var.get():
            self.ax.set_xticks([])
        if not self.show_yticks_var.get():
            self.ax.set_yticks([])
            
        self.fig.tight_layout()
        self.canvas.draw()
        
    def _on_export(self):
        filepath = filedialog.asksaveasfilename(
            title="导出质谱图",
            defaultextension=".png",
            filetypes=[("PNG 图片", "*.png"), ("PDF 文件", "*.pdf"), ("SVG 文件", "*.svg"), ("所有文件", "*.*")])
        if filepath:
            try:
                self.fig.savefig(filepath, dpi=300, bbox_inches="tight")
                messagebox.showinfo("导出成功", f"质谱图已保存至:\n{filepath}")
            except Exception as e:
                messagebox.showerror("导出失败", f"导出过程中发生错误:\n{str(e)}")


class SMILESViewer:
    """SMILES 分子结构查看器（虚拟滚动版）"""

    # ── 布局与样式常量 ──
    COLS = 5                    # 每行最多显示的分子数
    IMG_SIZE = (280, 280)       # 每个分子结构图的像素尺寸
    CARD_PAD_X = 10             # 卡片水平间距
    CARD_PAD_Y = 8              # 卡片垂直间距
    SCROLL_SPEED = 60           # 鼠标滚轮每次滚动像素数

    # 配色方案 (极简白/亮色主题)
    BG_PRIMARY = "#ffffff"
    BG_SECONDARY = "#f0f2f5"
    BG_CARD = "#ffffff"
    BG_INPUT = "#f8f9fa"
    FG_PRIMARY = "#1a1a1a"
    FG_SECONDARY = "#5f6368"
    FG_ACCENT = "#1a73e8"
    FG_ACCENT2 = "#7047eb"
    FG_MASS = "#e67e22"
    FG_ERROR = "#d93025"
    BTN_BG = "#1a73e8"
    BTN_HOVER = "#1765cc"
    BTN_CLEAR_BG = "#d93025"
    BTN_CLEAR_HOVER = "#b3261e"
    BTN_EXPORT_BG = "#34a853"
    BTN_EXPORT_HOVER = "#2d9248"
    BORDER_COLOR = "#dadce0"
    HIGHLIGHT_COLOR = "#1a73e8"

    def __init__(self, root):
        self.root = root
        self.root.title("SMILES to Structure Viewer  |  分子结构可视化工具")
        self.root.geometry("1560x900")
        self.root.minsize(900, 600)
        self.root.configure(bg=self.BG_PRIMARY)

        # 设置窗口图标
        try:
            icon_path = os.path.join(os.path.dirname(__file__), "icon.png")
            if os.path.exists(icon_path):
                icon_img = tk.PhotoImage(file=icon_path)
                self.root.iconphoto(True, icon_img)
        except Exception:
            pass

        # ── 数据存储 ──
        self._photo_refs = []       # 防止 PhotoImage 被垃圾回收
        self._mol_data = []         # [(smiles, pil_img_or_None, mass_or_None), ...]

        # ── 虚拟滚动状态 ──
        self._scroll_y = 0          # 当前虚拟滚动偏移（像素）
        self._virtual_height = 0    # 虚拟内容总高度（像素）
        self._row_height = 0        # 每行高度（像素）
        self._total_rows = 0        # 总行数

        # ── 勾选框与交互变量 ──
        self.show_smiles_var = tk.BooleanVar(value=True)
        self.show_mass_var = tk.BooleanVar(value=False)
        self.zoom_var = tk.IntVar(value=280)    # 分子图片尺寸
        self.cols_var = tk.IntVar(value=5)      # 每行显示的列数
        self.export_res_var = tk.DoubleVar(value=2.0) # 导出分辨率倍率
        self.color_var = tk.StringVar(value="彩色") # 导出和显示的色彩模式
        self.line_width_var = tk.IntVar(value=2) # 分子连键的线条粗细
        self.font_scale_var = tk.DoubleVar(value=1.0) # 字母大小/粗细缩放
        self.transparent_bg_var = tk.BooleanVar(value=False) # 导出透明背景

        self._apply_styles()
        self._build_ui()

    # ────────────────────────────────────────────────────────
    #  样式
    # ────────────────────────────────────────────────────────
    def _apply_styles(self):
        style = ttk.Style()
        style.theme_use("clam")

        style.configure("Title.TLabel",
                        background=self.BG_PRIMARY,
                        foreground=self.FG_ACCENT,
                        font=("Segoe UI", 20, "bold"))

        style.configure("Subtitle.TLabel",
                        background=self.BG_PRIMARY,
                        foreground=self.FG_SECONDARY,
                        font=("Segoe UI", 10))

        style.configure("Input.TLabel",
                        background=self.BG_PRIMARY,
                        foreground=self.FG_PRIMARY,
                        font=("Segoe UI", 11))

        style.configure("Status.TLabel",
                        background=self.BG_PRIMARY,
                        foreground=self.FG_SECONDARY,
                        font=("Segoe UI", 9))

        # 自定义 Scrollbar 样式
        style.configure("Custom.Vertical.TScrollbar",
                        background=self.BG_SECONDARY,
                        troughcolor=self.BG_PRIMARY,
                        borderwidth=0)

    # ────────────────────────────────────────────────────────
    #  UI 构建
    # ────────────────────────────────────────────────────────
    def _build_ui(self):
        # ── 顶部标题区 ──
        header = tk.Frame(self.root, bg=self.BG_PRIMARY)
        header.pack(fill="x", padx=24, pady=(18, 0))

        ttk.Label(header, text="🧪 SMILES to Structure Viewer",
                  style="Title.TLabel").pack(side="left")
        ttk.Label(header, text="输入 SMILES，以逗号分隔，自动绘制分子结构",
                  style="Subtitle.TLabel").pack(side="left", padx=(16, 0), pady=(8, 0))

        # ── 输入区 ──
        input_frame = tk.Frame(self.root, bg=self.BG_PRIMARY)
        input_frame.pack(fill="x", padx=24, pady=(14, 0))

        ttk.Label(input_frame, text="SMILES 输入 :", style="Input.TLabel").pack(
            side="left", padx=(0, 8))

        self.entry = tk.Text(input_frame, height=3, wrap="word",
                             font=("Consolas", 11),
                             bg=self.BG_INPUT, fg=self.FG_PRIMARY,
                             insertbackground=self.FG_ACCENT,
                             selectbackground=self.BG_SECONDARY,
                             relief="flat", bd=0,
                             highlightthickness=1,
                             highlightcolor=self.HIGHLIGHT_COLOR,
                             highlightbackground=self.BORDER_COLOR)
        self.entry.pack(side="left", fill="x", expand=True, ipady=4)

        # ── 按钮 + 勾选框区 ──
        btn_frame = tk.Frame(self.root, bg=self.BG_PRIMARY)
        btn_frame.pack(fill="x", padx=24, pady=(10, 0))

        self._make_button(btn_frame, "🔬  绘制结构", self._on_draw,
                          self.BTN_BG, self.BTN_HOVER).pack(side="left", padx=(0, 8))
        self._make_button(btn_frame, "🗑  清空", self._on_clear,
                          self.BTN_CLEAR_BG, self.BTN_CLEAR_HOVER).pack(side="left", padx=(0, 8))
        self._make_button(btn_frame, "📥  导出图片", self._on_export,
                          self.BTN_EXPORT_BG, self.BTN_EXPORT_HOVER).pack(side="left", padx=(0, 8))
        self._make_button(btn_frame, "📋  示例", self._on_example,
                          "#2d6a4f", "#1b4332").pack(side="left", padx=(0, 8))
        self._make_button(btn_frame, "📈  绘制质谱图", self._open_ms_plotter,
                          "#f29900", "#c27a00").pack(side="left", padx=(0, 16))

        # ── 辅助设置区 ──
        settings_frame = tk.Frame(self.root, bg=self.BG_PRIMARY)
        settings_frame.pack(fill="x", padx=24, pady=(10, 0))

        # 勾选框
        tk.Label(settings_frame, text="显示内容:", bg=self.BG_PRIMARY,
                 fg=self.FG_SECONDARY, font=("Segoe UI", 9, "bold")).pack(side="left", padx=(0, 4))
        tk.Checkbutton(
            settings_frame, text="SMILES", variable=self.show_smiles_var,
            bg=self.BG_PRIMARY, fg=self.FG_PRIMARY,
            selectcolor="white", activebackground=self.BG_PRIMARY,
            activeforeground=self.FG_PRIMARY, font=("Segoe UI", 9),
            command=self._on_checkbox_changed, cursor="hand2"
        ).pack(side="left", padx=(0, 4))
        tk.Checkbutton(
            settings_frame, text="质量数", variable=self.show_mass_var,
            bg=self.BG_PRIMARY, fg=self.FG_PRIMARY,
            selectcolor="white", activebackground=self.BG_PRIMARY,
            activeforeground=self.FG_PRIMARY, font=("Segoe UI", 9),
            command=self._on_checkbox_changed, cursor="hand2"
        ).pack(side="left", padx=(0, 12))

        # 分隔线
        tk.Frame(settings_frame, bg=self.BORDER_COLOR, width=1).pack(side="left", fill="y", padx=8, pady=4)

        # 放大/列数设置
        tk.Label(settings_frame, text="排列列数:", bg=self.BG_PRIMARY,
                 fg=self.FG_SECONDARY, font=("Segoe UI", 9)).pack(side="left", padx=(4, 2))
        col_scale = tk.Scale(settings_frame, from_=1, to=10, variable=self.cols_var,
                              orient="horizontal", showvalue=True, bg=self.BG_PRIMARY,
                              highlightthickness=0, length=100, command=lambda e: self._on_checkbox_changed())
        col_scale.pack(side="left", padx=(0, 12))

        tk.Label(settings_frame, text="卡片尺寸 (缩放):", bg=self.BG_PRIMARY,
                 fg=self.FG_SECONDARY, font=("Segoe UI", 9)).pack(side="left", padx=(4, 2))
        zoom_scale = tk.Scale(settings_frame, from_=150, to=800, variable=self.zoom_var,
                               orient="horizontal", showvalue=True, bg=self.BG_PRIMARY,
                               highlightthickness=0, length=150, command=lambda e: self._on_checkbox_changed())
        zoom_scale.pack(side="left", padx=(0, 12))

        # 导出分辨率
        tk.Label(settings_frame, text="导出分辨率倍率:", bg=self.BG_PRIMARY,
                 fg=self.FG_SECONDARY, font=("Segoe UI", 9)).pack(side="left", padx=(4, 2))
        res_spin = tk.Spinbox(settings_frame, from_=1.0, to=10.0, increment=0.5,
                              textvariable=self.export_res_var, width=5, bg=self.BG_INPUT,
                              fg=self.FG_PRIMARY, bd=1, relief="flat")
        res_spin.pack(side="left", padx=(0, 8))

        tk.Label(settings_frame, text="图片色彩:", bg=self.BG_PRIMARY,
                 fg=self.FG_SECONDARY, font=("Segoe UI", 9)).pack(side="left", padx=(4, 2))
        color_cb = ttk.Combobox(settings_frame, textvariable=self.color_var, values=["彩色", "黑白", "分子图"], state="readonly", width=6)
        color_cb.pack(side="left", padx=(0, 12))
        color_cb.bind("<<ComboboxSelected>>", lambda e: self._on_draw())

        tk.Label(settings_frame, text="线条粗细:", bg=self.BG_PRIMARY,
                 fg=self.FG_SECONDARY, font=("Segoe UI", 9)).pack(side="left", padx=(4, 2))
        line_width_spin = tk.Spinbox(settings_frame, from_=1, to=10, increment=1,
                                     textvariable=self.line_width_var, width=3, bg=self.BG_INPUT,
                                     fg=self.FG_PRIMARY, bd=1, relief="flat", command=self._on_draw)
        line_width_spin.pack(side="left", padx=(0, 8))
        line_width_spin.bind("<Return>", lambda e: self._on_draw())

        tk.Label(settings_frame, text="字母(显粗)大小:", bg=self.BG_PRIMARY,
                 fg=self.FG_SECONDARY, font=("Segoe UI", 9)).pack(side="left", padx=(4, 2))
        font_scale_spin = tk.Spinbox(settings_frame, from_=0.2, to=3.0, increment=0.1,
                                     textvariable=self.font_scale_var, width=4, bg=self.BG_INPUT,
                                     fg=self.FG_PRIMARY, bd=1, relief="flat", command=self._on_draw)
        font_scale_spin.pack(side="left", padx=(0, 12))
        font_scale_spin.bind("<Return>", lambda e: self._on_draw())

        tk.Frame(settings_frame, bg=self.BORDER_COLOR, width=1).pack(side="left", fill="y", padx=8, pady=4)
        tk.Checkbutton(
            settings_frame, text="透明背景", variable=self.transparent_bg_var,
            bg=self.BG_PRIMARY, fg=self.FG_PRIMARY,
            selectcolor="white", activebackground=self.BG_PRIMARY,
            activeforeground=self.FG_PRIMARY, font=("Segoe UI", 9), cursor="hand2"
        ).pack(side="left", padx=(0, 4))

        # 状态栏
        self.status_var = tk.StringVar(value="就绪 — 请输入 SMILES")
        ttk.Label(settings_frame, textvariable=self.status_var,
                  style="Status.TLabel").pack(side="right")

        # ── 分隔线 ──
        tk.Frame(self.root, bg=self.BORDER_COLOR, height=1).pack(
            fill="x", padx=24, pady=(12, 0))

        # ── 可滚动显示区（虚拟滚动） ──
        container = tk.Frame(self.root, bg=self.BG_PRIMARY)
        container.pack(fill="both", expand=True, padx=24, pady=(10, 16))

        self.canvas = tk.Canvas(container, bg=self.BG_PRIMARY,
                                highlightthickness=0, bd=0)
        self.scrollbar = ttk.Scrollbar(container, orient="vertical",
                                       command=self._on_scrollbar,
                                       style="Custom.Vertical.TScrollbar")

        self.scrollbar.pack(side="right", fill="y")
        self.canvas.pack(side="left", fill="both", expand=True)

        # 绑定事件
        self.canvas.bind("<Configure>", self._on_canvas_resize)
        self.canvas.bind_all("<MouseWheel>", self._on_mousewheel)
        self.root.bind("<Control-Return>", lambda e: self._on_draw())

    # ────────────────────────────────────────────────────────
    #  辅助方法
    # ────────────────────────────────────────────────────────
    def _make_button(self, parent, text, command, bg, hover_bg):
        """创建带悬停效果的按钮"""
        btn = tk.Button(parent, text=text, command=command,
                        font=("Segoe UI", 10, "bold"),
                        bg=bg, fg="white", activebackground=hover_bg,
                        activeforeground="white",
                        relief="flat", bd=0, padx=18, pady=6,
                        cursor="hand2")
        btn.bind("<Enter>", lambda e: btn.configure(bg=hover_bg))
        btn.bind("<Leave>", lambda e: btn.configure(bg=bg))
        return btn

    @staticmethod
    def _calc_mass(mol):
        """计算分子的精确质量"""
        return Descriptors.ExactMolWt(mol)

    def _calc_row_height(self):
        """根据当前勾选状态计算每行像素高度"""
        h = self.zoom_var.get()    # 图片高度
        h += 28                 # 序号标签 + 上边距
        if self.show_smiles_var.get():
            h += 20             # SMILES 文本
        if self.show_mass_var.get():
            h += 18             # 质量数文本
        h += 12                 # 底部留白
        h += self.CARD_PAD_Y * 2  # 卡片上下间距
        return h

    # ────────────────────────────────────────────────────────
    #  虚拟滚动核心
    # ────────────────────────────────────────────────────────
    def _clamp_scroll(self):
        """将滚动位置限制在合法范围内"""
        canvas_h = max(1, self.canvas.winfo_height())
        max_scroll = max(0, self._virtual_height - canvas_h)
        self._scroll_y = max(0, min(self._scroll_y, max_scroll))

    def _update_scrollbar_position(self):
        """根据当前滚动位置更新滚动条"""
        canvas_h = max(1, self.canvas.winfo_height())
        if self._virtual_height <= canvas_h:
            self.scrollbar.set(0.0, 1.0)
        else:
            top = self._scroll_y / self._virtual_height
            bottom = (self._scroll_y + canvas_h) / self._virtual_height
            self.scrollbar.set(top, min(1.0, bottom))

    def _on_scrollbar(self, *args):
        """处理滚动条操作"""
        if not self._mol_data:
            return
        action = args[0]
        if action == "moveto":
            fraction = float(args[1])
            self._scroll_y = fraction * self._virtual_height
        elif action == "scroll":
            amount = int(args[1])
            unit = args[2]
            if unit == "units":
                self._scroll_y += amount * self.SCROLL_SPEED
            elif unit == "pages":
                self._scroll_y += amount * self.canvas.winfo_height()
        self._clamp_scroll()
        self._render_visible()
        self._update_scrollbar_position()

    def _on_mousewheel(self, event):
        """处理鼠标滚轮"""
        if not self._mol_data:
            return
        self._scroll_y -= (event.delta / 120) * self.SCROLL_SPEED
        self._clamp_scroll()
        self._render_visible()
        self._update_scrollbar_position()

    def _on_canvas_resize(self, event=None):
        """窗口大小改变时重新渲染"""
        if self._mol_data:
            self._clamp_scroll()
            self._render_visible()
            self._update_scrollbar_position()

    def _render_visible(self):
        """只渲染当前视口内可见的分子卡片（虚拟滚动核心）"""
        self.canvas.delete("all")
        self._photo_refs.clear()

        if not self._mol_data:
            return

        canvas_w = self.canvas.winfo_width()
        canvas_h = self.canvas.winfo_height()
        if canvas_w < 10 or canvas_h < 10:
            return

        cols = self.cols_var.get()
        card_w = canvas_w // cols
        row_h = self._row_height
        img_size_val = self.zoom_var.get()

        show_smiles = self.show_smiles_var.get()
        show_mass = self.show_mass_var.get()

        # 计算可见行范围（加上下各 1 行缓冲）
        first_visible_row = max(0, int(self._scroll_y // row_h) - 1)
        last_visible_row = min(self._total_rows - 1,
                               int((self._scroll_y + canvas_h) // row_h) + 1)

        for row in range(first_visible_row, last_visible_row + 1):
            for col in range(cols):
                idx = row * cols + col
                if idx >= len(self._mol_data):
                    break

                smi, pil_img, mass = self._mol_data[idx]

                # ── 坐标计算（相对于视口，不是绝对坐标） ──
                y_base = row * row_h - self._scroll_y
                x1 = col * card_w + self.CARD_PAD_X
                x2 = (col + 1) * card_w - self.CARD_PAD_X
                y1 = y_base + self.CARD_PAD_Y
                y2 = y_base + row_h - self.CARD_PAD_Y
                x_center = (x1 + x2) // 2

                # 卡片背景
                self.canvas.create_rectangle(
                    x1, y1, x2, y2,
                    fill=self.BG_CARD, outline=self.BORDER_COLOR, width=1)

                # 序号
                self.canvas.create_text(
                    x1 + 8, y1 + 6,
                    text=f"#{idx + 1}", anchor="nw",
                    fill=self.FG_ACCENT,
                    font=("Segoe UI", 9, "bold"))

                # 导出单个图片按钮
                btn_tag = f"export_btn_{idx}"
                self.canvas.create_text(
                    x2 - 8, y1 + 6,
                    text="📥 导出", anchor="ne",
                    fill=self.BTN_EXPORT_BG, activefill=self.BTN_EXPORT_HOVER,
                    font=("Segoe UI", 9, "underline"),
                    tags=("export_btn", btn_tag))
                self.canvas.tag_bind(btn_tag, "<Button-1>", lambda e, i=idx: self._export_single(i))
                self.canvas.tag_bind(btn_tag, "<Enter>", lambda e: self.canvas.config(cursor="hand2"))
                self.canvas.tag_bind(btn_tag, "<Leave>", lambda e: self.canvas.config(cursor=""))

                # 分子图片
                img_top = y1 + 24
                img_cy = img_top + img_size_val // 2

                if pil_img is not None:
                    # 动态缩放图片以适应缩放设置
                    if pil_img.size != (img_size_val, img_size_val):
                        display_img = pil_img.resize((img_size_val, img_size_val), Image.LANCZOS)
                    else:
                        display_img = pil_img
                    photo = ImageTk.PhotoImage(display_img)
                    self._photo_refs.append(photo)
                    self.canvas.create_image(x_center, img_cy, image=photo)
                else:
                    self.canvas.create_text(
                        x_center, img_cy,
                        text="⚠️\n无效 SMILES", justify="center",
                        fill=self.FG_ERROR,
                        font=("Segoe UI", 12, "bold"))

                # 分子结构图下方的文本信息
                text_y = img_top + img_size_val + 6

                if show_smiles:
                    # 截断过长的 SMILES 以适应卡片宽度
                    max_chars = max(10, (x2 - x1 - 16) // 7)
                    display_smi = smi if len(smi) <= max_chars else smi[:max_chars - 3] + "..."
                    self.canvas.create_text(
                        x_center, text_y,
                        text=display_smi, anchor="n",
                        fill=self.FG_PRIMARY,
                        font=("Consolas", 8))
                    text_y += 16

                if show_mass and mass is not None:
                    self.canvas.create_text(
                        x_center, text_y,
                        text=f"MW: {mass:.4f}", anchor="n",
                        fill=self.FG_MASS,
                        font=("Consolas", 9, "bold"))

    # ────────────────────────────────────────────────────────
    #  核心逻辑
    # ────────────────────────────────────────────────────────
    def _parse_smiles(self):
        """解析输入框中的 SMILES 字符串列表"""
        raw = self.entry.get("1.0", "end").strip()
        if not raw:
            return []
        parts = re.split(r'[,;\n]+', raw)
        return [s.strip() for s in parts if s.strip()]

    def _draw_molecule(self, smiles, size=None):
        """使用 RDKit 绘制单个分子，返回 (PIL Image, mol) 或 (None, None)"""
        if size is None:
            size = self.IMG_SIZE
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return None, None

        # 分子图模式 — 球棍模型渲染
        if hasattr(self, 'color_var') and self.color_var.get() == "分子图":
            return self._draw_molecular_graph(mol, size)

        try:
            options = Draw.MolDrawOptions()
            if hasattr(self, 'color_var') and self.color_var.get() == "黑白":
                options.useBWAtomPalette()
                
            current_size = size if size else self.IMG_SIZE
            ratio = current_size[0] / self.IMG_SIZE[0]
            
            if hasattr(self, 'line_width_var'):
                base_lw = float(self.line_width_var.get())
                options.bondLineWidth = max(1, int(base_lw * ratio))
                
            if hasattr(self, 'font_scale_var'):
                font_scale = float(self.font_scale_var.get())
                # 动态设置字体大小边界以实现字母尺寸缩放(视觉上的显粗)
                options.minFontSize = max(1, int(6 * font_scale * ratio))
                options.maxFontSize = max(1, int(40 * font_scale * ratio))
                
            img = Draw.MolToImage(mol, size=size, options=options)
        except Exception:
            # 回退处理: 若旧版 RDKit 等不支持 options 传参
            img = Draw.MolToImage(mol, size=size)
            if hasattr(self, 'color_var') and self.color_var.get() == "黑白":
                img = img.convert("L").convert("RGB")
                
        return img, mol

    def _draw_molecular_graph(self, mol, size):
        """绘制 3D 风格的球棍模型 (Molecular Graph)"""
        try:
            AllChem.Compute2DCoords(mol)
        except Exception:
            return None, mol
        conf = mol.GetConformer()

        positions = []
        for i in range(mol.GetNumAtoms()):
            pos = conf.GetAtomPosition(i)
            positions.append((pos.x, pos.y))
        if not positions:
            return None, mol

        # CPK 配色方案
        cpk = {
            'C': (144,144,144), 'N': (48,80,248), 'O': (240,13,13),
            'H': (230,230,230), 'F': (144,224,80), 'S': (255,215,48),
            'P': (255,128,0), 'Cl': (31,240,31), 'Br': (166,41,41),
            'I': (148,0,148),
        }
        default_c = (255, 20, 147)

        w, h = size
        pad = min(w, h) * 0.18
        xs = [p[0] for p in positions]
        ys = [p[1] for p in positions]
        rx = max(max(xs) - min(xs), 1.0)
        ry = max(max(ys) - min(ys), 1.0)
        scale = min((w - 2 * pad) / rx, (h - 2 * pad) / ry)
        mx, my = (min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2

        screen = [(w/2 + (x - mx)*scale, h/2 - (y - my)*scale) for x, y in positions]

        # 原子/键尺寸
        atom_r = max(8, int(min(w, h) * 0.042))
        bond_w = max(4, int(atom_r * 0.55))
        if hasattr(self, 'font_scale_var'):
            atom_r = max(4, int(atom_r * float(self.font_scale_var.get())))
        if hasattr(self, 'line_width_var'):
            bond_w = max(2, int(bond_w * float(self.line_width_var.get()) / 2.0))

        img = Image.new("RGBA", (w, h), (255, 255, 255, 255))
        draw = ImageDraw.Draw(img)
        bf = (170, 170, 175)
        bh = (210, 210, 215)

        # ─── 绘制化学键 ───
        for bond in mol.GetBonds():
            i1, i2 = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            x1, y1 = screen[i1]
            x2, y2 = screen[i2]
            dx, dy = x2 - x1, y2 - y1
            length = math.sqrt(dx*dx + dy*dy)
            if length < 0.1:
                continue
            nx_n, ny_n = -dy / length, dx / length
            bt = bond.GetBondTypeAsDouble()

            if bt == 2.0:
                off = bond_w * 0.55
                lw = max(2, bond_w // 2)
                for s in (1, -1):
                    draw.line([(x1+nx_n*off*s, y1+ny_n*off*s),
                               (x2+nx_n*off*s, y2+ny_n*off*s)], fill=bf, width=lw)
            elif bt == 3.0:
                off = bond_w * 0.75
                lw = max(2, bond_w // 2)
                draw.line([(x1, y1), (x2, y2)], fill=bf, width=lw)
                for s in (1, -1):
                    draw.line([(x1+nx_n*off*s, y1+ny_n*off*s),
                               (x2+nx_n*off*s, y2+ny_n*off*s)], fill=bf, width=lw)
            else:
                draw.line([(x1, y1), (x2, y2)], fill=bf, width=bond_w)
                draw.line([(x1-0.5, y1-0.5), (x2-0.5, y2-0.5)],
                          fill=bh, width=max(1, bond_w // 3))

        # ─── 绘制原子 (3D 球体) ───
        sph_cache = {}
        for i, atom in enumerate(mol.GetAtoms()):
            sx, sy = screen[i]
            sym = atom.GetSymbol()
            bc = cpk.get(sym, default_c)
            if sym not in sph_cache:
                sph_cache[sym] = self._create_sphere(atom_r, bc)
            sph = sph_cache[sym]
            img.paste(sph, (int(sx) - sph.width // 2, int(sy) - sph.height // 2), sph)

        result = Image.new("RGB", (w, h), (255, 255, 255))
        result.paste(img, (0, 0), img)
        return result, mol

    @staticmethod
    def _create_sphere(radius, base_color):
        """生成带 Phong 光照的 3D 球体图像"""
        d = radius * 2 + 2
        rc, gc, bc = float(base_color[0]), float(base_color[1]), float(base_color[2])
        y_a, x_a = np.ogrid[-radius-1:radius+1, -radius-1:radius+1]
        xf, yf = x_a.astype(np.float64), y_a.astype(np.float64)
        dsq = xf**2 + yf**2
        rf = float(max(1, radius))
        mask = dsq <= rf**2

        nx = np.where(mask, xf/rf, 0.0)
        ny = np.where(mask, yf/rf, 0.0)
        nz = np.where(mask, np.sqrt(np.maximum(0.0, 1.0 - nx**2 - ny**2)), 0.0)

        lx, ly, lz = -0.35, -0.55, 0.75
        ll = math.sqrt(lx**2 + ly**2 + lz**2)
        lx, ly, lz = lx/ll, ly/ll, lz/ll

        diff = np.maximum(0.0, nx*lx + ny*ly + nz*lz)
        dot_nl = nx*lx + ny*ly + nz*lz
        spec = np.maximum(0.0, lz - 2.0*dot_nl*nz) ** 30

        inten = np.minimum(1.0, 0.28 + 0.68 * diff)
        r = np.clip(rc*inten + 255.0*spec*0.45, 0, 255)
        g = np.clip(gc*inten + 255.0*spec*0.45, 0, 255)
        b = np.clip(bc*inten + 255.0*spec*0.45, 0, 255)

        px = np.zeros((d, d, 4), dtype=np.uint8)
        px[:,:,0] = np.where(mask, r.astype(np.uint8), 0)
        px[:,:,1] = np.where(mask, g.astype(np.uint8), 0)
        px[:,:,2] = np.where(mask, b.astype(np.uint8), 0)
        px[:,:,3] = np.where(mask, 255, 0).astype(np.uint8)
        return Image.fromarray(px, "RGBA")

    def _prepare_molecules(self, smiles_list):
        """预处理所有分子：生成图片和计算质量"""
        self._mol_data.clear()
        success = 0
        fail = 0

        for smi in smiles_list:
            img, mol = self._draw_molecule(smi)
            if img is not None:
                mass = self._calc_mass(mol)
                self._mol_data.append((smi, img, mass))
                success += 1
            else:
                self._mol_data.append((smi, None, None))
                fail += 1

        return success, fail

    def _display_molecules(self, smiles_list):
        """预处理分子数据并启动虚拟滚动显示"""
        success, fail = self._prepare_molecules(smiles_list)

        # 计算布局参数
        cols = self.cols_var.get()
        self._total_rows = (len(self._mol_data) + cols - 1) // cols
        self._row_height = self._calc_row_height()
        self._virtual_height = self._total_rows * self._row_height

        # 重置滚动位置
        self._scroll_y = 0

        # 渲染可见区域
        self._render_visible()
        self._update_scrollbar_position()

        # 更新状态栏
        total = success + fail
        parts = [f"共 {total} 个分子"]
        if success:
            parts.append(f"✓ 成功 {success}")
        if fail:
            parts.append(f"✗ 失败 {fail}")
        parts.append(f"排列 {self._total_rows} 行 × {min(total, cols)} 列")
        self.status_var.set("  |  ".join(parts))

    # ────────────────────────────────────────────────────────
    #  按钮回调
    # ────────────────────────────────────────────────────────
    def _on_draw(self):
        smiles_list = self._parse_smiles()
        if not smiles_list:
            messagebox.showwarning("提示", "请输入至少一个 SMILES 字符串！")
            return
        self.status_var.set(f"正在绘制 {len(smiles_list)} 个分子结构…")
        self.root.update_idletasks()
        self._display_molecules(smiles_list)

    def _on_checkbox_changed(self):
        """设置项改变时，重新计算布局并刷新显示"""
        if self._mol_data:
            cols = self.cols_var.get()
            self._total_rows = (len(self._mol_data) + cols - 1) // cols
            self._row_height = self._calc_row_height()
            self._virtual_height = self._total_rows * self._row_height
            self._clamp_scroll()
            self._render_visible()
            self._update_scrollbar_position()

    def _on_clear(self):
        self.entry.delete("1.0", "end")
        self._mol_data.clear()
        self._photo_refs.clear()
        self._scroll_y = 0
        self._virtual_height = 0
        self.canvas.delete("all")
        self.scrollbar.set(0, 1)
        self.status_var.set("已清空 — 请输入 SMILES")

    def _export_single(self, idx):
        """导出指定的单个分子为图片"""
        if idx >= len(self._mol_data):
            return
            
        smi, img, mass = self._mol_data[idx]
        if img is None:
            messagebox.showinfo("提示", "该分子无效，无法导出。")
            return
            
        filepath = filedialog.asksaveasfilename(
            title=f"导出分子 #{idx + 1}",
            defaultextension=".png",
            initialfile=f"molecule_{idx+1}.png",
            filetypes=[("PNG 图片", "*.png"), ("SVG 矢量图", "*.svg"), ("所有文件", "*.*")])
        if not filepath:
            return

        ext = os.path.splitext(filepath)[1].lower()

        # ── SVG 矢量导出 ──
        if ext == ".svg":
            try:
                self._export_svg(filepath, [(smi, None, mass)])
                messagebox.showinfo("导出成功", f"SVG 已保存至:\n{filepath}")
            except Exception as e:
                messagebox.showerror("导出失败", str(e))
            return

        # ── PNG 位图导出 ──
        export_scale = self.export_res_var.get()
        base_size = self.zoom_var.get()
        sub_w = int(base_size * export_scale)
        sub_h = int(base_size * export_scale)
        transparent = self.transparent_bg_var.get()

        show_smiles = self.show_smiles_var.get()
        show_mass = self.show_mass_var.get()

        label_line_h = int(18 * export_scale)
        label_padding = int(6 * export_scale)
        text_lines = (1 if show_smiles else 0) + (1 if show_mass else 0)
        label_area_h = (label_line_h * text_lines + label_padding) if text_lines > 0 else 0
        cell_h = sub_h + label_area_h

        bg = (255,255,255,0) if transparent else (255,255,255,255)
        canvas_img = Image.new("RGBA", (sub_w, cell_h), bg)

        try:
            font_size = int(12 * export_scale)
            try:
                font = ImageFont.truetype("consola.ttf", font_size)
                font_bold = ImageFont.truetype("consolab.ttf", font_size)
            except Exception:
                font = ImageFont.load_default()
                font_bold = font

            draw = ImageDraw.Draw(canvas_img)
            mol_img, _ = self._draw_molecule(smi, size=(sub_w, sub_h))
            if mol_img:
                mol_img = mol_img.convert("RGBA")
                if transparent:
                    mol_img = self._make_transparent(mol_img)
                canvas_img.paste(mol_img, (0, 0), mol_img)

            text_y = sub_h + label_padding
            if show_smiles:
                max_chars = sub_w // 7
                display_smi = smi if len(smi) <= max_chars else smi[:max_chars - 3] + "..."
                draw.text((sub_w // 2, text_y), display_smi, fill="black", font=font, anchor="mt")
                text_y += label_line_h
            if show_mass and mass is not None:
                draw.text((sub_w // 2, text_y), f"MW: {mass:.4f}", fill="#555555", font=font_bold, anchor="mt")

            canvas_img.save(filepath, "PNG")
            messagebox.showinfo("导出成功", f"单个分子已保存至:\n{filepath}")
        except Exception as e:
            messagebox.showerror("导出失败", f"导出过程中发生错误:\n{str(e)}")

    def _on_export(self):
        """将当前显示的分子结构导出为一张大图（分批绘制 + PIL 拼接）"""
        if not self._mol_data:
            messagebox.showinfo("提示", "没有可导出的分子结构，请先绘制。")
            return

        filepath = filedialog.asksaveasfilename(
            title="导出分子结构图",
            defaultextension=".png",
            filetypes=[("PNG 图片", "*.png"), ("SVG 矢量图", "*.svg"), ("所有文件", "*.*")])
        if not filepath:
            return

        valid_entries = [(smi, img, mass) for smi, img, mass in self._mol_data
                         if img is not None]
        if not valid_entries:
            messagebox.showwarning("提示", "没有有效的分子结构可导出。")
            return

        ext = os.path.splitext(filepath)[1].lower()

        # ── SVG 矢量导出 ──
        if ext == ".svg":
            try:
                self._export_svg(filepath, valid_entries)
                self.status_var.set(f"已导出至: {filepath}")
                messagebox.showinfo("导出成功", f"SVG 矢量图已保存至:\n{filepath}")
            except Exception as e:
                self.status_var.set("导出失败")
                messagebox.showerror("导出失败", str(e))
            return

        # ── PNG 位图导出 ──
        show_smiles = self.show_smiles_var.get()
        show_mass = self.show_mass_var.get()
        transparent = self.transparent_bg_var.get()

        export_scale = self.export_res_var.get()
        base_size = self.zoom_var.get()
        sub_w = int(base_size * export_scale)
        sub_h = int(base_size * export_scale)

        label_line_h = int(18 * export_scale)
        label_padding = int(6 * export_scale)
        n = len(valid_entries)
        cols = self.cols_var.get()
        rows = (n + cols - 1) // cols

        text_lines = (1 if show_smiles else 0) + (1 if show_mass else 0)
        label_area_h = (label_line_h * text_lines + label_padding) if text_lines > 0 else 0
        cell_h = sub_h + label_area_h
        total_w = cols * sub_w
        total_h = rows * cell_h

        self.status_var.set(f"正在导出 {n} 个分子结构 (分辨率倍率: {export_scale}x)…")
        self.root.update_idletasks()

        bg = (255,255,255,0) if transparent else (255,255,255,255)
        canvas_img = Image.new("RGBA", (total_w, total_h), bg)

        try:
            font_size = int(12 * export_scale)
            try:
                font = ImageFont.truetype("consola.ttf", font_size)
                font_bold = ImageFont.truetype("consolab.ttf", font_size)
            except Exception:
                font = ImageFont.load_default()
                font_bold = font

            draw = ImageDraw.Draw(canvas_img)

            for i, (smi, pil_img, mass) in enumerate(valid_entries):
                r = i // cols
                c = i % cols
                x = c * sub_w
                y = r * cell_h

                mol_img, _ = self._draw_molecule(smi, size=(sub_w, sub_h))
                if mol_img:
                    mol_img = mol_img.convert("RGBA")
                    if transparent:
                        mol_img = self._make_transparent(mol_img)
                    canvas_img.paste(mol_img, (x, y), mol_img)

                text_y = y + sub_h + label_padding
                if show_smiles:
                    max_chars = sub_w // 7
                    display_smi = smi if len(smi) <= max_chars else smi[:max_chars - 3] + "..."
                    draw.text((x + sub_w // 2, text_y), display_smi,
                              fill="black", font=font, anchor="mt")
                    text_y += label_line_h
                if show_mass and mass is not None:
                    draw.text((x + sub_w // 2, text_y), f"MW: {mass:.4f}",
                              fill="#555555", font=font_bold, anchor="mt")

                if (i + 1) % 50 == 0 or i == n - 1:
                    self.status_var.set(f"导出进度: {i + 1}/{n}")
                    self.root.update_idletasks()

            canvas_img.save(filepath, "PNG")
            self.status_var.set(f"已导出至: {filepath}")
            messagebox.showinfo("导出成功", f"分子结构图已保存至:\n{filepath}")

        except Exception as e:
            self.status_var.set("导出失败")
            messagebox.showerror("导出失败", f"导出过程中发生错误:\n{str(e)}")

    # ────────────────────────────────────────────────────────
    #  导出辅助方法
    # ────────────────────────────────────────────────────────
    @staticmethod
    def _make_transparent(img):
        """将白色/近白色像素转为透明"""
        img = img.convert("RGBA")
        arr = np.array(img)
        white = (arr[:,:,0] > 248) & (arr[:,:,1] > 248) & (arr[:,:,2] > 248)
        arr[white, 3] = 0
        return Image.fromarray(arr, "RGBA")

    def _export_svg(self, filepath, entries):
        """导出一个或多个分子为 SVG 矢量图"""
        export_scale = self.export_res_var.get()
        base_size = self.zoom_var.get()
        sub_w = int(base_size * export_scale)
        sub_h = int(base_size * export_scale)
        n = len(entries)
        cols = self.cols_var.get() if n > 1 else 1
        rows = (n + cols - 1) // cols
        total_w = cols * sub_w
        total_h = rows * sub_h
        transparent = self.transparent_bg_var.get()
        is_graph = self.color_var.get() == "分子图"

        bg_rect = "" if transparent else f'<rect width="{total_w}" height="{total_h}" fill="white"/>'
        all_defs = []
        all_body = []

        for i, (smi, _, _) in enumerate(entries):
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                continue
            r_idx = i // cols
            c_idx = i % cols
            ox = c_idx * sub_w
            oy = r_idx * sub_h

            if is_graph:
                defs_s, body_s = self._mol_graph_svg_parts(mol, sub_w, sub_h, f"m{i}_")
                all_defs.append(defs_s)
                all_body.append(f'<g transform="translate({ox},{oy})">{body_s}</g>')
            else:
                svg_text = self._mol_to_svg_text(mol, sub_w, sub_h)
                inner = re.search(r'<svg[^>]*>(.*)</svg>', svg_text, re.DOTALL)
                if inner:
                    all_body.append(f'<g transform="translate({ox},{oy})">{inner.group(1)}</g>')

            if n > 1 and ((i+1) % 50 == 0 or i == n-1):
                self.status_var.set(f"SVG 导出进度: {i+1}/{n}")
                self.root.update_idletasks()

        defs_block = "\n".join(all_defs)
        body_block = "\n".join(all_body)
        svg = (f'<?xml version="1.0" encoding="UTF-8"?>\n'
               f'<svg xmlns="http://www.w3.org/2000/svg" width="{total_w}" height="{total_h}" '
               f'viewBox="0 0 {total_w} {total_h}">\n'
               f'<defs>{defs_block}</defs>\n{bg_rect}\n{body_block}\n</svg>')
        with open(filepath, "w", encoding="utf-8") as f:
            f.write(svg)

    def _mol_to_svg_text(self, mol, w, h):
        """使用 RDKit 生成标准分子 SVG"""
        drawer = Draw.MolDraw2DSVG(w, h)
        opts = drawer.drawOptions()
        if self.color_var.get() == "黑白":
            opts.useBWAtomPalette()
        if self.transparent_bg_var.get():
            opts.setBackgroundColour((1, 1, 1, 0))
        ratio = w / self.IMG_SIZE[0]
        if hasattr(self, 'line_width_var'):
            opts.bondLineWidth = max(1, int(float(self.line_width_var.get()) * ratio))
        if hasattr(self, 'font_scale_var'):
            fs = float(self.font_scale_var.get())
            opts.minFontSize = max(1, int(6 * fs * ratio))
            opts.maxFontSize = max(1, int(40 * fs * ratio))
        drawer.DrawMolecule(mol)
        drawer.FinishDrawing()
        return drawer.GetDrawingText()

    def _mol_graph_svg_parts(self, mol, w, h, prefix=""):
        """生成球棍模型的 SVG defs 和 body 部分"""
        AllChem.Compute2DCoords(mol)
        conf = mol.GetConformer()
        positions = [(conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y)
                     for i in range(mol.GetNumAtoms())]
        if not positions:
            return "", ""

        cpk = {'C':(144,144,144),'N':(48,80,248),'O':(240,13,13),'H':(230,230,230),
               'F':(144,224,80),'S':(255,215,48),'P':(255,128,0),'Cl':(31,240,31),
               'Br':(166,41,41),'I':(148,0,148)}
        dc = (255,20,147)

        pad = min(w,h)*0.18
        xs=[p[0] for p in positions]; ys=[p[1] for p in positions]
        rx=max(max(xs)-min(xs),1.0); ry=max(max(ys)-min(ys),1.0)
        sc=min((w-2*pad)/rx,(h-2*pad)/ry)
        mx2=(min(xs)+max(xs))/2; my2=(min(ys)+max(ys))/2
        sp=[(w/2+(x-mx2)*sc, h/2-(y-my2)*sc) for x,y in positions]

        ar=max(8,int(min(w,h)*0.042)); bw=max(4,int(ar*0.55))
        if hasattr(self,'font_scale_var'): ar=max(4,int(ar*float(self.font_scale_var.get())))
        if hasattr(self,'line_width_var'): bw=max(2,int(bw*float(self.line_width_var.get())/2.0))

        defs_parts=[]; bonds_svg=[]; atoms_svg=[]; used=set()

        for bond in mol.GetBonds():
            i1,i2=bond.GetBeginAtomIdx(),bond.GetEndAtomIdx()
            x1,y1=sp[i1]; x2,y2=sp[i2]
            dx,dy=x2-x1,y2-y1; ln=math.sqrt(dx*dx+dy*dy)
            if ln<0.1: continue
            nx_n,ny_n=-dy/ln,dx/ln; bt=bond.GetBondTypeAsDouble()
            if bt==2.0:
                o=bw*0.55; lw=max(2,bw//2)
                for s in(1,-1): bonds_svg.append(f'<line x1="{x1+nx_n*o*s:.1f}" y1="{y1+ny_n*o*s:.1f}" x2="{x2+nx_n*o*s:.1f}" y2="{y2+ny_n*o*s:.1f}" stroke="#AAAAAF" stroke-width="{lw}" stroke-linecap="round"/>')
            elif bt==3.0:
                o=bw*0.75; lw=max(2,bw//2)
                bonds_svg.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="#AAAAAF" stroke-width="{lw}" stroke-linecap="round"/>')
                for s in(1,-1): bonds_svg.append(f'<line x1="{x1+nx_n*o*s:.1f}" y1="{y1+ny_n*o*s:.1f}" x2="{x2+nx_n*o*s:.1f}" y2="{y2+ny_n*o*s:.1f}" stroke="#AAAAAF" stroke-width="{lw}" stroke-linecap="round"/>')
            else:
                bonds_svg.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="#AAAAAF" stroke-width="{bw}" stroke-linecap="round"/>')

        for i,atom in enumerate(mol.GetAtoms()):
            sx,sy=sp[i]; sym=atom.GetSymbol(); r,g,b=cpk.get(sym,dc)
            gid=f"{prefix}g_{sym}"
            if sym not in used:
                used.add(sym)
                lr,lg,lb=min(255,int(r*1.4+80)),min(255,int(g*1.4+80)),min(255,int(b*1.4+80))
                dr,dg,db=int(r*0.55),int(g*0.55),int(b*0.55)
                defs_parts.append(f'<radialGradient id="{gid}" cx="35%" cy="35%" r="65%">'
                    f'<stop offset="0%" stop-color="rgb({lr},{lg},{lb})"/>'
                    f'<stop offset="100%" stop-color="rgb({dr},{dg},{db})"/></radialGradient>')
            atoms_svg.append(f'<circle cx="{sx:.1f}" cy="{sy:.1f}" r="{ar}" fill="url(#{gid})" '
                f'stroke="rgb({int(r*0.35)},{int(g*0.35)},{int(b*0.35)})" stroke-width="0.5"/>')

        return "\n".join(defs_parts), "\n".join(bonds_svg)+"\n"+"\n".join(atoms_svg)

    def _open_ms_plotter(self):
        """打开独立的质谱图绘制窗口"""
        if not MATPLOTLIB_AVAILABLE:
            messagebox.showerror("错误", "当前环境未安装 matplotlib，无法使用质谱图绘制功能。\n请运行 pip install matplotlib 进行安装。")
            return
        MassSpecPlotter(self.root)

    def _on_example(self):
        """填入示例 SMILES"""
        examples = (
            "CCO, c1ccccc1, CC(=O)O, CC(=O)Oc1ccccc1C(=O)O, "
            "CN1C=NC2=C1C(=O)N(C(=O)N2C)C, "
            "CC12CCC3C(C1CCC2O)CCC4=CC(=O)CCC34C, "
            "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O, "
            "C(C(F)(F)F)(C(F)(F)F)O, "
            "C(=O)(C(F)(F)C(F)(F)C(F)(F)C(F)(F)F)O, "
            "O=S(=O)(O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F, "
            "c1cc(ccc1N)S(=O)(=O)N"
        )
        self.entry.delete("1.0", "end")
        self.entry.insert("1.0", examples)


def main():
    root = tk.Tk()

    # 设置 DPI 感知 (Windows 高分辨率屏幕)
    try:
        from ctypes import windll
        windll.shcore.SetProcessDpiAwareness(1)
    except Exception:
        pass

    app = SMILESViewer(root)
    root.mainloop()


if __name__ == "__main__":
    main()
