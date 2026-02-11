<div align="center">
  <img src="icon.png" width="128" />
  <h1>SMILES to Structure Viewer (SMILES 分子结构可视化工具)</h1>
</div>

![License](https://img.shields.io/badge/license-MIT-blue.svg)
![Python](https://img.shields.io/badge/python-3.8%2B-blue)
![RDKit](https://img.shields.io/badge/rdkit-latest-green)

A powerful, user-friendly GUI application for visualizing chemical structures from SMILES strings. Built with Python, `tkinter`, and `RDKit`.

这是一个强大且易用的 GUI 应用程序，用于将 SMILES 字符串批量转换为分子结构图。基于 Python、`tkinter` 和 `RDKit` 构建。

![Screenshot](screenshot_placeholder.png)
*(Run the app and export an image to replace this placeholder / 运行程序并导出一张图片来替换此占位符)*

## ✨ Features (功能特性)

- **Batch Processing (批量处理)**: Input multiple SMILES strings separated by commas, newlines, or semicolons.
  - 支持输入多个以逗号、换行或分号分隔的 SMILES 字符串。
- **High Performance (高性能)**: Uses virtual scrolling technology to display thousands of molecules smoothly without lagging.
  - 采用虚拟滚动技术，流畅显示数千个分子，不受 tkinter 像素限制。
- **Interactive UI (交互式界面)**:
  - **SMILES Display**: View the SMILES string below each structure.
  - **Mass Calculation**: Automatically calculates and displays Exact Molecular Weight.
  - **Toggle Views**: Show/hide SMILES or Mass via checkboxes.
- **Export (导出)**: Export all displayed structures to a single high-quality PNG image.
  - 将所有结构导出为一张高质量 PNG 图片（支持自动拼接，无大小限制）。
- **Dark Mode (深色模式)**: A modern, scientific dark theme for comfortable viewing.
  - 现代科学风深色主题，视觉体验舒适。

## 🛠 Installation (安装)

Ensure you have [Anaconda](https://www.anaconda.com/) or [Miniconda](https://docs.conda.io/en/latest/miniconda.html) installed.

确保您已安装 Anaconda 或 Miniconda。

```bash
# 1. Create a new environment (recommended)
#    创建一个新环境（推荐）
conda create -n smartpfas python=3.9

# 2. Activate the environment
#    激活环境
conda activate smartpfas

# 3. Install required packages
#    安装依赖
conda install -c conda-forge rdkit
pip install pillow
```

## 🚀 Usage (使用方法)

```bash
# Run the application
# 运行程序
python smiles_to_structure.py
```

1.  **Paste SMILES**: Paste your SMILES strings into the input box.
    - 在输入框粘贴您的 SMILES 字符串。
2.  **Draw**: Click "Draw Structure" (🔬 绘制结构) or press `Ctrl+Enter`.
    - 点击绘制按钮或按 `Ctrl+Enter`。
3.  **Scroll**: Use your mouse wheel to browse through molecules.
    - 使用鼠标滚轮浏览分子。
4.  **Export**: Click "Export Image" (📥 导出图片) to save the result.
    - 点击导出按钮保存结果。

## 🤝 Contributing (贡献)

Contributions are welcome! Please feel free to submit a Pull Request.

欢迎贡献代码！请随时提交 Pull Request。

## 📄 License (开源协议)

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

本项目采用 MIT 开源协议。

---
**Author**: yxcsu
**Repository**: [https://github.com/yxcsu/smiles_to_struc](https://github.com/yxcsu/smiles_to_struc)
