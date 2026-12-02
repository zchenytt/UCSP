import Statistics
using CairoMakie
Makie.update_theme!(
    fonts = (
        regular = "Times New Roman",
        bold = "Times New Roman Bold",
        italic = "Times New Roman Italic",
        bold_italic = "Times New Roman Bold Italic",
    )
)
f = Figure();
cV = Makie.wong_colors();
ddjx = rich("等代价线"; font = "SimSun");
# S = 3
F2SP = 5000 / 10^7 * [11484.46, 15969.91, 19722.92, 2687.16, 17919.2, 10814.42, 7991.19, 20336.42, 13082.76, 12839.03, 16472.92, 24138.18, 29142.08, 15662.44, 12884.0, 12983.47, 12228.45, 10003.04, 14656.85, 13255.19, 18624.2, 15309.08, 18841.31, 3513.91, 22328.37, 23015.92, 11856.54, 19124.35, 22047.91, 15699.74, 17423.93, 25441.36, 18782.07, 18887.17, 16917.24, 18751.72, 26207.39, 11903.17, 9541.7, 10278.53];
TSSP = 5000 / 10^7 * [10653.59, 15413.93, 18738.92, 2607.63, 17240.95, 9970.48, 7640.64, 19641.23, 12166.14, 12671.0, 16330.14, 23642.61, 28868.05, 14959.84, 12497.56, 13449.27, 11584.0, 9957.79, 13639.01, 12434.5, 17883.63, 14520.05, 18993.74, 3334.34, 21097.02, 22497.17, 10853.6, 17975.61, 21645.83, 15253.81, 17137.13, 25400.91, 18224.31, 18164.66, 16091.52, 18059.54, 25843.87, 11106.37, 9198.27, 9487.78];
ratio = TSSP ./ F2SP;
ylb = rich("总运行代价/10", superscript("7"), "\$"; font = "SimSun");
ax = Axis(f[1,1]; title = rich("测试结果散点图"; font = "SimSun"), ylabel = ylb, xgridvisible=false, ygridvisible=false);
scatter!(ax, F2SP, TSSP); ablines!(ax, 0, 1; label = ddjx, color = :gray, linestyle = :dash)
axislegend(ax, position = :rb)
ax = Axis(f[1,2]; title = rich("测试结果厢线图"; font = "SimSun"),
yticksvisible=false, yticklabelsvisible=false,
ylabel = rich(rich("S"; font=:italic), " = 3"),
yaxisposition = :right, ylabelcolor = cV[1])
hidespines!(ax);hidexdecorations!(ax)
ax = Axis(f[1,2]; ylabel = rich("所提策略对基准策略的代价比值"; font = "SimSun") , xticksvisible=false, xticklabelsvisible=false, xgridvisible=false, ygridvisible=false);
boxplot!(ax, fill(1., 40), ratio)
# S = 12
runtime = [6852, 7194, 6445, 7905, 5120, 6985, 6907, 8339, 7440, 7425, 7176, 6580, 7711, 6405, 6879, 7811, 7465, 7487, 6442, 8032, 6827, 5402, 5588, 6517, 5721, 7687, 6214, 6275, 6052, 6427, 6750, 7175, 6958, 6909, 7419, 6460, 7809, 6789, 6397, 7040];
F2SP = 5000 / 10^7 * [23646.43, 4358.97, 17249.49, 14095.63, 10043.76, 12090.75, 14316.37, 18148.22, 28003.03, 23776.49, 12541.97, 12930.3, 12178.26, 24904.31, 25158.87, 21576.17, 30089.56, 17676.93, 14867.05, 22497.39, 19619.16, 19017.73, 28027.35, 27411.3, 23339.5, 15507.93, 5852.21, 19484.34, 25627.21, 13481.07, 8918.41, 23925.41, 12131.55, 13328.54, 9262.61, 10339.55, 13972.05, 11648.15, 18370.43, 16325.73];
TSSP = 5000 / 10^7 * [23327.2, 3892.49, 16310.23, 13031.45, 9449.7, 11622.58, 14244.73, 17279.36, 27757.62, 23990.93, 11169.24, 12509.51, 11426.76, 24411.32, 24521.7, 20813.98, 29616.06, 17114.45, 14051.49, 22146.2, 19373.92, 19774.5, 28160.08, 26746.63, 23385.44, 14345.22, 5185.43, 19337.48, 24819.67, 12791.45, 8452.45, 23682.33, 11856.45, 12903.78, 8661.8, 9781.98, 12826.12, 10143.99, 18005.23, 15492.14];
ratio = TSSP ./ F2SP;
ax = Axis(f[2,1]; ylabel = ylb, xlabel = ylb, xgridvisible=false, ygridvisible=false);
scatter!(ax, F2SP, TSSP; color = cV[3]); ablines!(ax, 0, 1; label = ddjx, color = :gray, linestyle = :dash)
axislegend(ax, position = :rb)
ax = Axis(f[2,2];  yticksvisible=false, yticklabelsvisible=false,
ylabel = rich(rich("S"; font=:italic), " = 12"),
yaxisposition = :right, ylabelcolor = cV[3])
hidespines!(ax);hidexdecorations!(ax)
ax = Axis(f[2,2]; ylabel = rich("所提策略对基准策略的代价比值"; font = "SimSun"), xticksvisible=false, xticklabelsvisible=false, xgridvisible=false, ygridvisible=false);
boxplot!(ax, fill(1., 40), ratio; color = cV[3])
save("RH_S_3_and_12_scatter_boxplot.svg", f)
