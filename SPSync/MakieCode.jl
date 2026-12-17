rErr(l,u) = abs((l-u)/u);
import JLD2
D = first(JLD2.load("S1_2000_Log_Dict.jld2")).second;
using CairoMakie
Makie.update_theme!(
    fonts = (
        regular = "Times New Roman",
        bold = "Times New Roman Bold",
        italic = "Times New Roman Italic",
        bold_italic = "Times New Roman Bold Italic",
    )
)
import StatsBase, Statistics, Random
function hist2d!(ax, x, y)
    h = StatsBase.fit(StatsBase.Histogram, (x, y))
    (hx, hy), hw = h.edges, h.weights
    heatmap!(ax, hx, hy, hw; colormap = :Blues)
end;
function scatterfit!(ax, x, y)
    xba, yba = map(Statistics.mean, (x, y))
    b = sum((x - xba)*(y - yba) for (x,y)=zip(x,y)) / sum((x - xba)^2 for x=x)
    a = yba - (b)xba
    scatter!(ax, x, y)
    ablines!(ax, a, b; color = :tomato)
end;
cV = Makie.wong_colors(); # a color vector of length 7

kfe() = rich(rich("K";font=:italic), superscript("f"), "=");
Seq() = rich(rich("S";font=:italic), "=");
_lds(t) = ifelse(t,"采用人工合成负荷，","采用真实负荷，")
lds(t) = rich(_lds(t); font="SimSun")
Ps = rich("频数"; font="SimSun");
Sint,isRenGong,KfFlt = 1, false, 0.75;
cAd = D[Sint, isRenGong, KfFlt];
tiTle = rich(Seq(),"$Sint, ",lds(isRenGong),kfe(),string(KfFlt),
"，在40个随机算例下的测试结果分布 (对角线-直方图, 上三角-2D直方图, 下三角-散点图)
(首行子图的上标注注释它所在列的所有x轴数据；末列子图的右标注注释它所在行的所有y轴数据)";
font="SimSun");
grbl, grbu = cAd["GRB"];
myl, myu = cAd["lu"];
da = 100 .* [map(rErr, grbl, grbu), map(rErr, myl, myu), map(rErr, grbl, myu)];
dla = map(x -> rich(x; font="SimSun"), ["直接求解", "所提算法", "混合指标"]);
dclr = cV[4:-1:2];
Xd = rich("相对间隙/%";font="SimSun");
f = Figure(; size = (800, 600));
for i=1:3
    ax2 = Axis(f[i,3];ylabel=dla[i],ylabelcolor=dclr[i],yticklabelsvisible=false,yticksvisible=false,yaxisposition=:right,xgridvisible=false,ygridvisible=false); hidespines!(ax2); hidexdecorations!(ax2)
end
ax13 = Axis(f[1,3]; ylabel=Xd,title=dla[3],titlecolor=dclr[3],xgridvisible=false,ygridvisible=false)
ax12 = Axis(f[1,2]; ylabel=Xd,title=dla[2],titlecolor=dclr[2],xgridvisible=false,ygridvisible=false)
ax11 = Axis(f[1,1]; title=dla[1],titlecolor=dclr[1],ylabel=Ps,ylabelcolor=dclr[1],yticklabelcolor=dclr[1],ytickcolor=dclr[1], xgridvisible=false, ygridvisible=false);
ax22 = Axis(f[2,2]; ylabel=Ps,ylabelcolor=dclr[2],yticklabelcolor=dclr[2],ytickcolor=dclr[2], xgridvisible=false, ygridvisible=false);
ax33 = Axis(f[3,3]; xlabel=Xd,ylabel=Ps,ylabelcolor=dclr[3],yticklabelcolor=dclr[3],ytickcolor=dclr[3], xgridvisible=false, ygridvisible=false);
ax23 = Axis(f[2,3]; ylabel=Xd,xgridvisible=false,ygridvisible=false);
ax21 = Axis(f[2,1]; ylabel=Xd,xgridvisible=false,ygridvisible=false);
ax31 = Axis(f[3,1]; ylabel=Xd,xlabel=Xd,xgridvisible=false,ygridvisible=false);
ax32 = Axis(f[3,2]; ylabel=Xd,xlabel=Xd,xgridvisible=false,ygridvisible=false);
for (ax,da,cl) = zip((ax11,ax22,ax33),da,dclr)
    hist!(ax, da; color = cl, bins = 30)
end
scatterfit!(ax21, da[1], da[2]);
hist2d!(ax12, da[2], da[1]);
scatterfit!(ax31, da[1], da[3]);
hist2d!(ax13, da[3], da[1]);
scatterfit!(ax32, da[2], da[3]);
hist2d!(ax23, da[3], da[2]);
Label(f[0, :], tiTle)
save("S1_false_0p75.svg", f)










f = Figure(; size = (600, 400));
cAd = D[2000, true, 1.0];
# tiTle = rich(rich("S"; font = :italic), " = 127，考虑不同地理位置上母线负荷的不同模式，传输线容量缩放系数为0.75，在随机种子为0至39时的测试结果分布"; font="SimSun");
myl, myu = cAd["lu"];
da = 100 .* [map(rErr, myl, myu)];
dla = map(x -> rich(x; font="SimSun"), ["传输线容量缩放系数为1.0"]);
dclr = cV[[3]];
# only the upper triangle will be transposed, hence leave it to the end
ax11 = Axis(f[1,1]; title = rich("直方图"; font = "SimSun"), ylabel = dla[1], yticklabelcolor = dclr[1], ytickcolor = dclr[1], xgridvisible=false, ygridvisible=false);
ax12 = Axis(f[1,2]; xticksvisible=false, xticklabelsvisible=false, title = rich("厢线图"; font = "SimSun"), xgridvisible=false, ygridvisible=false);
hist!(ax11, da[1]; color = dclr[1], bins = 30);
boxplot!(ax12, fill(1., 40), da[1]; color = dclr[1]);

cAd = D[2000, true, 0.75];
# tiTle = rich(rich("S"; font = :italic), " = 127，考虑不同地理位置上母线负荷的不同模式，传输线容量缩放系数为0.75，在随机种子为0至39时的测试结果分布"; font="SimSun");
myl, myu = cAd["lu"];
da = 100 .* [map(rErr, myl, myu)];
dla = map(x -> rich(x; font="SimSun"), ["传输线容量缩放系数为0.75"]);
dclr = cV[[3]];
# only the upper triangle will be transposed, hence leave it to the end
ax11 = Axis(f[2,1]; xlabel = rich("相对间隙/%"; font = "SimSun"), ylabel = dla[1], yticklabelcolor = dclr[1], ytickcolor = dclr[1], xgridvisible=false, ygridvisible=false);
ax12 = Axis(f[2,2]; xticksvisible=false, xticklabelsvisible=false, xgridvisible=false, ygridvisible=false);
hist!(ax11, da[1]; color = dclr[1], bins = 30);
boxplot!(ax12, fill(1., 40), da[1]; color = dclr[1]);
f
save("S2000_2_by_2_rgap.svg", f)







cV = Makie.wong_colors(); # a color vector of length 7
kfe() = rich(rich("K";font=:italic), superscript("f"), "=");
Seq() = rich(rich("S";font=:italic), "=");
_lds(t) = ifelse(t,"采用人工合成负荷,","采用真实负荷,")
lds(t) = rich(_lds(t); font="SimSun")
Ps = rich("频数"; font="SimSun");
Sint,isRenGong,KfFlt = 2000, true, 0.75;
cAd = D[Sint, isRenGong, KfFlt];
tiTle = rich(Seq(),"$Sint,",lds(isRenGong),kfe(),string(KfFlt),
",在40个随机算例下的测试结果分布 (对角线-直方图,上三角-2D直方图,下三角-散点图)
(首行子图的上标注注释它所在列的所有x轴数据；末列子图的右标注注释它所在行的所有y轴数据)";
font="SimSun");
Xd = rich("计算耗时/s";font="SimSun");
dla = map(x -> rich(x; font="SimSun"), ["主问题", "子问题LP", "强化割生成", "子问题评估"]);
dclr = cV[[4, 5, 6, 3]];
tm, tn = cAd["lp_time"];sb, ev = cAd["mip_time"];da = [tm, tn, sb, ev];
xticks = range(0., ceil(maximum(tm); digits = 2); length = 4);
f = Figure(; size = (800, 600));
for i=1:4
    ax2 = Axis(f[i,4];ylabel=dla[i],ylabelcolor=dclr[i],yticklabelsvisible=false,yticksvisible=false,yaxisposition=:right,xgridvisible=false,ygridvisible=false); hidespines!(ax2); hidexdecorations!(ax2)
end
xticklabelsize = 11;
ax14 = Axis(f[1,4]; ylabel=Xd,title=dla[4],titlecolor=dclr[4],xgridvisible=false,ygridvisible=false);
ax13 = Axis(f[1,3]; xticklabelsize=xticklabelsize,ylabel=Xd,title=dla[3],titlecolor=dclr[3],xgridvisible=false,ygridvisible=false);
ax12 = Axis(f[1,2]; ylabel=Xd,title=dla[2],titlecolor=dclr[2],xgridvisible=false,ygridvisible=false);
ax11 = Axis(f[1,1]; xticks=xticks,title=dla[1],titlecolor=dclr[1],ylabel=Ps,ylabelcolor=dclr[1],yticklabelcolor=dclr[1],ytickcolor=dclr[1], xgridvisible=false, ygridvisible=false);
ax22 = Axis(f[2,2]; ylabel=Ps,ylabelcolor=dclr[2],yticklabelcolor=dclr[2],ytickcolor=dclr[2], xgridvisible=false, ygridvisible=false);
ax33 = Axis(f[3,3]; xticklabelsize=xticklabelsize,ylabel=Ps,ylabelcolor=dclr[3],yticklabelcolor=dclr[3],ytickcolor=dclr[3], xgridvisible=false, ygridvisible=false);
ax44 = Axis(f[4,4]; xlabel=Xd,ylabel=Ps,ylabelcolor=dclr[4],yticklabelcolor=dclr[4],ytickcolor=dclr[4], xgridvisible=false, ygridvisible=false);
ax24 = Axis(f[2,4]; ylabel=Xd,xgridvisible=false,ygridvisible=false);
ax23 = Axis(f[2,3]; xticklabelsize=xticklabelsize,ylabel=Xd,xgridvisible=false,ygridvisible=false);
ax21 = Axis(f[2,1]; xticks=xticks,ylabel=Xd,xgridvisible=false,ygridvisible=false);
ax34 = Axis(f[3,4]; ylabel=Xd,xgridvisible=false,ygridvisible=false);
ax32 = Axis(f[3,2]; ylabel=Xd,xgridvisible=false,ygridvisible=false);
ax31 = Axis(f[3,1]; xticks=xticks,ylabel=Xd,xgridvisible=false,ygridvisible=false);
ax43 = Axis(f[4,3]; xticklabelsize=xticklabelsize,xlabel=Xd,ylabel=Xd,xgridvisible=false,ygridvisible=false);
ax42 = Axis(f[4,2]; xlabel=Xd,ylabel=Xd,xgridvisible=false,ygridvisible=false);
ax41 = Axis(f[4,1]; xticks=xticks,xlabel=Xd,ylabel=Xd,xgridvisible=false,ygridvisible=false);
for (ax,da,cl) = zip((ax11,ax22,ax33,ax44),da,dclr)
    hist!(ax, da; color = cl, bins = 30)
end
scatterfit!(ax21, da[1], da[2]);
hist2d!(ax12, da[2], da[1]);
scatterfit!(ax31, da[1], da[3]);
hist2d!(ax13, da[3], da[1]);
scatterfit!(ax41, da[1], da[4]);
hist2d!(ax14, da[4], da[1]);
scatterfit!(ax32, da[2], da[3]);
hist2d!(ax23, da[3], da[2]);
scatterfit!(ax42, da[2], da[4]);
hist2d!(ax24, da[4], da[2]);
scatterfit!(ax43, da[3], da[4]);
hist2d!(ax34, da[4], da[3]);
Label(f[0, :], tiTle)
save("S2000_true_0p75_time.svg", f)







function scatterfit!(ax, x, y; c)
    xba, yba = map(Statistics.mean, (x, y))
    b = sum((x - xba)*(y - yba) for (x,y)=zip(x,y)) / sum((x - xba)^2 for x=x)
    a = yba - (b)xba
    scatter!(ax, x, y; color = c)
    ablines!(ax, a, b; color = :tomato)
end;
ylb = map(x -> rich(x; font="SimSun"), ["Benders割分离次数", "sBen割分离次数"]);
f = Figure(; size = (800, 300));
ax = Axis(f[1,4], yticklabelsvisible=false, yticksvisible=false, ygridvisible=false, ylabelcolor=cV[1], ylabel = rich(kfe(),"1.0"; font = "SimSun"), yaxisposition = :right)
hidespines!(ax)
hidexdecorations!(ax)
ax = Axis(f[2,4], yticklabelsvisible=false, yticksvisible=false, ygridvisible=false, ylabelcolor=cV[3], ylabel = rich(kfe(),"0.75"; font = "SimSun"), yaxisposition = :right)
hidespines!(ax)
hidexdecorations!(ax)
bn, sb = D[1, true, 1.]["Ncut_off"];
ax = Axis(f[1,1]; ylabel = ylb[2], title = rich(rich("S"; font = :italic), " = 1"), xgridvisible=false, ygridvisible=false);
scatterfit!(ax, bn, sb; c = cV[1]);
bn, sb = D[1, true, .75]["Ncut_off"];
ax = Axis(f[2,1]; ylabel = ylb[2], xlabel = ylb[1], xgridvisible=false, ygridvisible=false);
scatterfit!(ax, bn, sb; c = cV[3]);
bn, sb = D[5, true, 1.]["Ncut_off"];
ax = Axis(f[1,2]; title = rich(rich("S"; font = :italic), " = 5"), xgridvisible=false, ygridvisible=false);
scatterfit!(ax, bn, sb; c = cV[1]);
bn, sb = D[5, true, .75]["Ncut_off"];
ax = Axis(f[2,2]; xgridvisible=false, xlabel = ylb[1], ygridvisible=false);
scatterfit!(ax, bn, sb; c = cV[3]);
bn, sb = D[127, true, 1.]["Ncut_off"];
ax = Axis(f[1,3]; title = rich(rich("S"; font = :italic), " = 127"), xgridvisible=false, ygridvisible=false);
scatterfit!(ax, bn, sb; c = cV[1]);
bn, sb = D[127, true, .75]["Ncut_off"];
ax = Axis(f[2,3]; xgridvisible=false, xlabel = ylb[1], ygridvisible=false);
scatterfit!(ax, bn, sb; c = cV[3]);
bn, sb = D[2000, true, 1.]["Ncut_off"];
ax = Axis(f[1,4]; title = rich(rich("S"; font = :italic), " = 2000"), xgridvisible=false, ygridvisible=false);
scatterfit!(ax, bn, sb; c = cV[1]);
bn, sb = D[2000, true, .75]["Ncut_off"];
ax = Axis(f[2,4]; xgridvisible=false,  xlabel = ylb[1], ygridvisible=false);
scatterfit!(ax, bn, sb; c = cV[3]);
Label(f[0, :], rich(
    "采用人工合成负荷，在4种不同的",
    rich("S";font=:italic),
    "和两类不同的",
    rich(rich("K";font=:italic), superscript("f")),
    "条件下的测试结果"; font = "SimSun")
)
save("Ncut_off_8_subplots.svg", f)









using CairoMakie
Makie.update_theme!(
    fonts = (
        regular = "Times New Roman",
        bold = "Times New Roman Bold",
        italic = "Times New Roman Italic",
        bold_italic = "Times New Roman Bold Italic",
    )
)
ma(i) = ifelse(i,:star5,:rect)
tiTle = rich("按次序添加的割平面的分离程度(Benders:■; 增强Benders:★)";font="SimSun")
yla = rich(rich("分离程度"; font="SimSun"), rich("Sep"; font=:italic), superscript("a"))
ylr = rich(rich("相对分离程度"; font="SimSun"), rich("Sep"; font=:italic), superscript("r"))
xla = rich("割平面的索引"; font="SimSun")
is = 1:22;
issb = Bool[0,0,0,0,0,1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 0, 1,1,1,1,0];
vio = [3.742807e+03,4.440208e+02,1.197502e+02,9.321830e+01,4.690274e+01,72.26346,37.78607, 53.20073, 45.16542, 35.4157, 17.33149, 29.0386, 1.85089, 9.699975, 2.566302, 4.63899, 1.378303e+02, 47.93633, 6.759645, 1.424072, 8.742687, 4.379785e+01];
rgc = [1.105214,0.3425853,0.08853899,0.07023133,0.03634808,0.05487223, 0.02926432, 0.04067226, 0.03385738, 0.02663591, 0.01320239, 0.02189609, 0.001429935, 0.007410297, 0.001965453, 0.00354196, 9.480363e-02, 0.03509685, 0.005097091, 0.001077393, 0.006577272, 3.226614e-02];
cl = (:blue, :magenta3)
f = Figure(; size=(500,300), figure_padding = 1.);
ax1 = Axis(f[1,1]; title=tiTle, xlabel=xla, ylabel=yla, ylabelcolor=cl[1], xticks = 1:22, yscale=log10, yticklabelcolor = cl[1], xgridvisible=false, ygridvisible=false);
ax2 = Axis(f[1,1]; ylabel=ylr, ylabelcolor=cl[2], yscale=log10, ygridvisible=false, yticklabelcolor = cl[2], yaxisposition = :right)
hidespines!(ax2); hidexdecorations!(ax2)
for i = is
    scatter!(ax1, is[i], vio[i]; markersize = 16, color = cl[1], marker = ma(issb[i]))
    scatter!(ax2, is[i], rgc[i]; markersize = 11, color = cl[2], marker = ma(issb[i]))
end
annotation!(ax1, [(5, 5)]; text = [rich("前9个为根节点上添加\n之后为分支定界树上添加";font = "SimSun")])
save("BenCutSeriesAnnot.svg", f)

