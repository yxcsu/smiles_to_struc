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
from rdkit.Chem import Draw, Descriptors
from PIL import Image, ImageTk, ImageDraw, ImageFont
import re
import io
import os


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
                          "#2d6a4f", "#1b4332").pack(side="left", padx=(0, 16))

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
        img = Draw.MolToImage(mol, size=size)
        return img, mol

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

    def _on_export(self):
        """将当前显示的分子结构导出为一张大图（分批绘制 + PIL 拼接）"""
        if not self._mol_data:
            messagebox.showinfo("提示", "没有可导出的分子结构，请先绘制。")
            return

        filepath = filedialog.asksaveasfilename(
            title="导出分子结构图",
            defaultextension=".png",
            filetypes=[("PNG 图片", "*.png"), ("所有文件", "*.*")])
        if not filepath:
            return

        # 收集有效分子数据
        valid_entries = [(smi, img, mass) for smi, img, mass in self._mol_data
                         if img is not None]
        if not valid_entries:
            messagebox.showwarning("提示", "没有有效的分子结构可导出。")
            return

        show_smiles = self.show_smiles_var.get()
        show_mass = self.show_mass_var.get()

        # ── 布局参数 ──
        export_scale = self.export_res_var.get()
        base_size = self.zoom_var.get()
        sub_w = int(base_size * export_scale)
        sub_h = int(base_size * export_scale)
        
        label_line_h = int(18 * export_scale)        # 每行文字高度
        label_padding = int(6 * export_scale)       # 文字区上边距
        n = len(valid_entries)
        cols = self.cols_var.get()
        rows = (n + cols - 1) // cols

        # 计算文字区域高度
        text_lines = 0
        if show_smiles:
            text_lines += 1
        if show_mass:
            text_lines += 1
        label_area_h = (label_line_h * text_lines + label_padding) if text_lines > 0 else 0

        cell_h = sub_h + label_area_h
        total_w = cols * sub_w
        total_h = rows * cell_h

        self.status_var.set(f"正在导出 {n} 个分子结构 (分辨率倍率: {export_scale}x)…")
        self.root.update_idletasks()

        # ── 创建大画布并逐个绘制 ──
        canvas_img = Image.new("RGB", (total_w, total_h), "white")

        try:
            # 尝试加载字体用于文字标注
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

                # 重新绘制分子以获得最高分辨率（保证导出清晰，不只是缩放低清图）
                mol_img, _ = self._draw_molecule(smi, size=(sub_w, sub_h))
                
                if mol_img:
                    canvas_img.paste(mol_img, (x, y))

                # 绘制文字标注
                text_y = y + sub_h + label_padding
                if show_smiles:
                    # 截断过长的 SMILES
                    max_chars = sub_w // 7
                    display_smi = smi if len(smi) <= max_chars else smi[:max_chars - 3] + "..."
                    draw.text((x + sub_w // 2, text_y), display_smi,
                              fill="black", font=font, anchor="mt")
                    text_y += label_line_h
                if show_mass and mass is not None:
                    draw.text((x + sub_w // 2, text_y), f"MW: {mass:.4f}",
                              fill="#555555", font=font_bold, anchor="mt")

                # 更新进度
                if (i + 1) % 50 == 0 or i == n - 1:
                    self.status_var.set(f"导出进度: {i + 1}/{n}")
                    self.root.update_idletasks()

            canvas_img.save(filepath, "PNG")
            self.status_var.set(f"已导出至: {filepath}")
            messagebox.showinfo("导出成功", f"分子结构图已保存至:\n{filepath}")

        except Exception as e:
            self.status_var.set("导出失败")
            messagebox.showerror("导出失败", f"导出过程中发生错误:\n{str(e)}")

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
