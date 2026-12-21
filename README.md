# chart-curve-digitizer

从印刷品截图、扫描件或论文图中提取科学 XY 曲线数据的 WorkBuddy / AI-agent 技能。它采用“像素级标定 + 半自动引导追踪”，不是让视觉大模型直接估读数字。

## 能力

- 自动检测外图框四角，对轻微倾斜或梯形扫描做透视校正
- 用实际主/次网格峰标定线性、半对数或双对数坐标
- 清除密集虚线网格，并用矩形/多边形掩膜排除图例、文字框和引线
- 每条曲线用少量粗引导点指定分支，动态规划沿法向吸附到真实中心线
- 支持多条邻近曲线的受限搜索与独立追踪
- 导出源像素、校正像素、物理坐标、对数值、可见墨迹、插值标记和追踪偏移
- 生成叠加检查图、重绘图、并排对比图和 JSON 质量报告

## 适用边界

适合白底、深色墨迹的 XY 曲线图，尤其是带密集虚线网格的扫描函数图、危险性曲线、标定曲线和谱线。

不适合直接用于柱状图、饼图、极坐标图、三维曲面、严重遮挡的图，以及两条曲线合并到无法区分却仍要求精确分离的情况。本技能是**半自动**流程：新图需要设置掩膜和粗引导，并人工查看叠加图确认。

## 安装

技能核心文件是 `SKILL.md`、`scripts/`、`references/` 和 `assets/`。将本仓库放入 agent 的用户级技能目录，例如：

```text
~/.workbuddy/skills/chart-curve-digitizer/
```

安装 Python 依赖（Python 3.10+）：

```bash
pip install -r requirements.txt
```

## 快速开始

1. 复制 `assets/psha_config.json`，修改 `image`、`output_dir` 和 `axes`。
2. 运行准备阶段，检查图框、网格标定与参考坐标图：

```bash
python scripts/digitize.py prepare --config path/to/config.json
```

3. 查看输出目录中的 `00_frame_overlay.png` 和 `04_rectified_reference.png`。在配置的 `cleanup` 中填写校正图坐标下的标注框/引线掩膜，再运行 `prepare`，检查 `02_clean_masked.png`。
4. 在 `series` 中为每条曲线填写粗引导点 `guide_rect_px`，然后运行：

```bash
python scripts/digitize.py run --config path/to/config.json
```

5. 逐张检查 `overlay_rectified.png`、`overlay_source.png`、`redraw.png` 和 `comparison.png`。

核心参数、坐标变换、误差公式和排错表见 [`references/configuration.md`](references/configuration.md)；agent 的完整工作流见 [`SKILL.md`](SKILL.md)。

## 配置最小示例

```json
{
  "image": "source.png",
  "output_dir": "digitized",
  "canvas": [900, 1200],
  "axes": {
    "x": {"scale": "log", "min": 1, "max": 1000, "label": "A (cm/s^2)"},
    "y": {"scale": "log", "min": 0.0001, "max": 1, "label": "Exceedance probability"}
  },
  "cleanup": {
    "grid_half_width": 3.0,
    "annotation_rects": [[626, 62, 830, 158]],
    "annotation_polygons": []
  },
  "series": [
    {
      "name": "Series A",
      "guide_rect_px": [[30, 20], [230, 180], [500, 600], [760, 1180]],
      "normal_search_px": 6.0,
      "spline_smoothing_px": 0.6
    }
  ]
}
```

`guide_rect_px` 的坐标以 `04_rectified_reference.png` 上的标尺为准。`guide_source_px` 和 `guide_data` 也可作为引导输入。

## 输出文件

| 文件 | 说明 |
|---|---|
| `calibration.json` | 图框角点、边线拟合、单应矩阵、网格匹配和残差 |
| `curves_dense.csv` | 曲线逐点数据与像素/质量字段 |
| `curves_grid.csv` | 对数或线性等距横坐标上的插值结果；空白表示超出有效域，不是 0 |
| `overlay_rectified.png` | 提取中心线叠加在透视校正图上 |
| `overlay_source.png` | 提取中心线经逆变换叠加在原图上 |
| `redraw.png` | 仅使用提取坐标重绘的双对数/半对数/线性图 |
| `comparison.png` | 原图与重绘图并排对比 |
| `validation_metrics.json` | 可见墨迹比例、插值比例、追踪偏移、数据范围和端点 |
| `02_clean_masked.png` | 去网格和去标注后的清理图，供审计 |

## 实测案例：PSHA 危险性曲线

在一张 758×1035 的扫描 PSHA 双对数 hazard curve 上测试（曲线对应 1 年、50 年、100 年）：

- 横轴 26 条内部网格匹配，标定 RMS 1.65 px
- 纵轴 35 条内部网格匹配，标定 RMS 1.40 px
- 三条曲线分别提取 568、520、505 个中心线点
- 网格标定折合约 1.3%（X）和 1.1%（Y）的 RMS 相对量级

原始扫描图和示例产物未随仓库发布。PDF 是位图时没有真值表，因此这些指标衡量的是像素保真与内部一致性，不是对原始表格数据的认证误差；曲线与图框粘连的端部会被截断而不会外推。

## 仓库结构

```text
SKILL.md                     agent 工作流与排错规则
scripts/digitize.py          核心命令行程序
references/configuration.md  完整配置、数学公式与限制
assets/psha_config.json      PSHA 示例配置模板
requirements.txt             Python 依赖
```

## 许可证

MIT License，见 [`LICENSE`](LICENSE)。
