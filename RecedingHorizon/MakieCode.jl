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
ylb = rich("所提策略总运行代价/10", superscript("7"), "\$"; font = "SimSun");
xlb = rich("基准策略总运行代价/10", superscript("7"), "\$"; font = "SimSun");
ax = Axis(f[1,1]; title = rich("（各）40组算例结果的散点图"; font = "SimSun"), ylabel = ylb, xgridvisible=false, ygridvisible=false);
scatter!(ax, F2SP, TSSP); ablines!(ax, 0, 1; label = ddjx, color = :gray, linestyle = :dash)
axislegend(ax, position = :rb)
ax = Axis(f[1,2]; title = rich("各自测试结果的厢线图"; font = "SimSun"),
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
ax = Axis(f[2,1]; ylabel = ylb, xlabel = xlb, xgridvisible=false, ygridvisible=false);
scatter!(ax, F2SP, TSSP; color = cV[3]); ablines!(ax, 0, 1; label = ddjx, color = :gray, linestyle = :dash)
axislegend(ax, position = :rb)
ax = Axis(f[2,2];  yticksvisible=false, yticklabelsvisible=false,
ylabel = rich(rich("S"; font=:italic), " = 12"),
yaxisposition = :right, ylabelcolor = cV[3])
hidespines!(ax);hidexdecorations!(ax)
ax = Axis(f[2,2]; xlabel = rich("（各）40组算例结果组成的样本"; font = "SimSun"), ylabel = rich("所提策略对基准策略的代价比值"; font = "SimSun"), xticksvisible=false, xticklabelsvisible=false, xgridvisible=false, ygridvisible=false);
boxplot!(ax, fill(1., 40), ratio; color = cV[3])
save("RH_S_3_and_12_scatter_boxplot.svg", f)









# Only to show Physical Dispatch Results
fuel = 1e-5 * 5000 * [155.47361421084645, 148.44441724609035, 139.62196182531196, 131.4600420241839, 128.7325562554451, 116.87838495778314, 108.39922968423299, 102.80996742207074, 104.99328110346062, 102.97993881252502, 92.07831684413662, 88.91316026853048, 88.51358731281911, 75.3513761508031, 68.83472991496983, 64.91509759297941, 62.724745931199436, 62.17553667578111, 65.95701771380322, 72.4270738328866, 79.06851059789109, 85.79663287456403, 90.0988054966377, 73.80476594245232];
buyur = 1e-5 * 5000 * [3.3413982430279296, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
gcur = 1e-5 * 5000 * [0.1710203069597398, 0.0, 33.48935025705958, 13.603252190765375, 0.0, 17.509124240149298, 29.284301017894887, 0.18714635823321402, 0.0, 0.0, 1.098943399738492, 0.33295893545578253, 0.0, 0.0, 22.743305348277275, 41.67489999932443, 33.89393100470717, 19.616822260500257, 1.2845184976098967, 2.010399633087008, 1.97627195549466, 0.0, 0.0, 0.4434798370591597];
susd = 1e-5 * 5000 * [47.4341, 6.1819999999999995, 0.3988, 0.0, 68.93679999999999, 5.0424, 0.0, 42.377199999999995, 170.04940000000005, 7.3032, 0.8426, 0.0, 2.4794, 4.0325999999999995, 4.5825000000000005, 0.0, 0.0, 0.0, 4.6049999999999995, 23.848200000000002, 30.324199999999994, 31.814300000000003, 58.7881, 7.0249999999999995];
p = [73.73, 73.51, 69.76, 67.22, 77.05, 71.79, 68.2, 66.6, 79.84, 83.7, 79.47, 78.57, 78.79, 72.09, 70.6, 70.07, 69.67, 69.89, 72.92, 75.04, 77.25, 85.43, 92.49, 81.89];
x = [15, 19, 19, 19, 31, 30, 30, 31, 49, 57, 57, 57, 57, 50, 50, 51, 51, 51, 54, 54, 54, 60, 67, 62];
l = [110.1, 101.59, 94.63, 89.71, 87.16, 85.73, 85.8, 86.93, 92.62, 97.86, 102.55, 107.37, 106.41, 99.56, 96.05, 95.19, 98.61, 108.53, 122.9, 122.67, 118.3, 116.32, 113.06, 105.98];
w = [37.09, 28.08, 42.17, 30.0, 10.11, 28.19, 37.69, 24.92, 12.78, 14.16, 26.47, 31.23, 27.61, 34.09, 49.03, 59.22, 59.08, 61.24, 61.7, 54.02, 43.53, 33.58, 20.58, 32.57];
using CairoMakie
l1 = rich("(a) 各个时段上系统内处于开机状态的常规机组数目"; font="SimSun")
l2 = rich("(b) 各个时段上系统供需平衡相关的各项系统级合计功率的比较"; font="SimSun")
l3 = rich("(c) 各个时段上的各项代价"; font="SimSun")
f = Figure(; size = (800, 600));
axu = Axis(f[1,1]; ylabel = rich("机组数目"; font = "SimSun"), title = l1, xticks = 0:2:23, xgridvisible = false, ygridvisible = false);
scatterlines!(axu, 0:23, x);
ax = Axis(f[2,1]; ylabel = rich("功率/p.u."; font="SimSun"), title = l2, xticks = 0:2:23, xgridvisible = false, ygridvisible = false);
l_m_w = l - w;
scatterlines!(ax, 0:23, p; marker = :star4, linestyle=:dash, label = rich("常规机组出力"; font="SimSun"));
scatterlines!(ax, 0:23, l; label = rich("负荷"; font="SimSun"));
scatterlines!(ax, 0:23, w; marker = :ltriangle, label = rich("风电机组出力"; font="SimSun"));
lines!(ax, 0:23, l_m_w; color = :black, linestyle = :dot, label = rich("负荷减风电"; font = "SimSun"));
Legend(f[2,2], ax)
axc = Axis(f[3,1]; ylabel = rich("代价/10", superscript("5"), "\$"; font="SimSun"), xlabel = rich("时段索引/h"; font = "SimSun"), title = l3, xticks = 0:2:23, xgridvisible = false, ygridvisible = false);
scatterlines!(axc, 0:23, susd; linestyle = :dash, label = rich("机组启停代价"; font = "SimSun"));
scatterlines!(axc, 0:23, fuel; marker = :star4, label = rich("机组发电代价"; font = "SimSun"));
scatterlines!(axc, 0:23, gcur; label = rich("ρ的代价"; font = "SimSun"));
scatterlines!(axc, 0:23, buyur; marker = :star4, linestyle = :dot, color = :black, label = rich(rich("r"; font = :italic), superscript(rich("a"; font=:italic)), rich("的代价"; font="SimSun")));
Legend(f[3,2], axc)
save("physics_3subplots.svg", f)







omat = 1e-7 * 5000* [6076.3 7319.33 6592.05 1365.54 7514.68 4448.73 3268.89 6123.51 6820.38 4652.22 10267.61 9575.79 12908.92 6579.36 3907.52 6025.19 6688.23 4123.8 4894.65 5961.18 9350.8 5791.82 7577.07 2515.21 12633.07 12011.59 6681.92 10338.01 6689.34 5619.45 8451.87 7555.74 7477.28 7351.62 10475.75 7104.01 8068.46 5927.25 6177.8 6055.38; 4820.47 7231.88 6360.27 1311.25 7222.45 4370.57 3159.01 5098.68 6809.59 4604.75 9444.49 9352.6 10456.27 6373.1 3779.88 6004.29 6223.39 3553.01 4680.89 5738.57 9238.91 5097.75 7445.41 2515.08 10308.8 8427.18 6626.68 10135.95 5603.12 5319.6 7944.57 7019.37 7290.42 6842.35 8571.06 6562.05 7845.58 5829.93 5998.19 6029.82; 4426.82 7229.17 6340.14 1311.25 7169.22 4358.94 3153.28 5064.86 6809.59 4604.96 9441.75 9348.94 10288.16 6372.95 3773.66 6003.85 6219.89 3513.53 4676.16 5727.94 9238.91 5093.86 7434.18 2515.06 9430.61 8304.47 6615.58 10133.35 5486.39 5294.19 7932.47 7010.47 7269.0 6817.32 8449.04 6530.22 7845.96 5829.44 5998.19 6029.33];
using CairoMakie
Cs = 1:40;
f = Figure(; size = (700, 400));
l1 = rich(rich("K"; font=:italic), superscript("f"), "= 0.75", rich("（紧约束）"; font = "SimSun"))
l2 = rich(rich("K"; font=:italic), superscript("f"), "= 1.0", rich("（正常约束）"; font = "SimSun"))
l3 = rich(rich("K"; font=:italic), superscript("f"), "= Inf", rich("（无约束）"; font = "SimSun"))
xl = rich("随机生成40个算例的索引"; font = "SimSun");
yl = rich("代价/10", superscript("7"), "\$"; font = "SimSun");
ax = Axis(f[1,1]; xlabel=xl, ylabel=yl, xticks = 1:2:40, xgridvisible=false, ygridvisible=false);
barplot!(ax, Cs, omat[1,:]; label=l1)
barplot!(ax, Cs, omat[2,:]; label=l2)
barplot!(ax, Cs, omat[3,:]; label=l3)
axislegend(ax; position = :lt)
save("Kf_0p75_1_Inf.svg", f)



lobs = [29, 39, 52, 57, 169];
lvs = [2.4435000000000002, 2.6595, 5.609250000000001, 3.132, 5.8455];
vv = [[1.88, 1.97, 1.44, 1.92, 2.44, 2.44, 1.89, 2.14, 2.38, 2.33, 2.44, 2.01, 1.75, 2.44, 2.05, 1.98, 1.66, 1.95, 0.86, 1.35, 0.77, 0.67, 0.7, 1.63], [2.37, 2.52, 2.66, 2.66, 2.66, 2.66, 2.66, 2.53, 2.28, 2.48, 2.22, 2.26, 2.17, 2.44, 2.66, 2.62, 2.64, 2.66, 1.83, 1.95, 2.29, 2.12, 1.96, 2.37], [5.53, 5.61, 5.61, 5.61, 5.61, 5.61, 5.61, 5.61, 5.61, 5.61, 5.61, 5.42, 4.66, 5.48, 5.61, 5.27, 5.31, 4.86, 2.69, 3.32, 3.2, 2.83, 2.57, 3.94], [2.58, 3.13, 3.13, 2.9, 3.13, 3.09, 2.83, 2.16, 1.71, 1.97, 1.57, 1.56, 1.84, 1.54, 1.69, 1.73, 1.43, 2.07, 1.94, 1.52, 2.07, 1.94, 1.47, 1.17], [5.69, 5.7, 5.11, 5.85, 5.85, 5.85, 5.85, 5.85, 5.85, 5.85, 5.85, 5.85, 5.08, 5.85, 5.85, 5.28, 5.54, 4.7, 2.73, 3.29, 3.3, 3.1, 3.22, 5.85]]
using CairoMakie
tt = rich("波兰2383节点系统中五条指定索引传输线上的功率流时序以及它们各自的限额"; font = "SimSun");
xlb = rich("时段索引/h"; font = "SimSun")
ylb = rich("传输功率/p.u."; font = "SimSun")
mav = (:circle, :star4, :ltriangle, :rtriangle, :rect);
Ts = 1:24;
f = Figure(; size = (600, 300));
ax = Axis(f[1,1]; xlabel = xlb, ylabel = ylb, title = tt, xticks = 1:2:24, xgridvisible=false, ygridvisible=false);
for (v, i, m) = zip(vv, lobs, mav)
    scatterlines!(ax, Ts, v; marker = m, label = string(i))
end
for (lv,m) = zip(lvs,mav)
    scatterlines!(ax, [1,24], fill(lv, 2); marker = m, linestyle = :dot, color = :black)
end
Legend(f[1,2], ax)
save("line_5_Flow_Limit_24h.svg",f)
