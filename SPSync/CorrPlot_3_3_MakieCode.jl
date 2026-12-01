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

cAd = D[1, false, .75];
tiTle = rich(rich("S"; font = :italic), " = 1，对各母线负荷采用相同模式，传输线容量缩放系数为0.75，在随机种子为0至39时的测试结果分布"; font="SimSun");
grbl, grbu = cAd["GRB"];
myl, myu = cAd["lu"];
da = 100 .* [map(rErr, grbl, grbu), map(rErr, myl, myu), map(rErr, grbl, myu)];
dla = map(x -> rich(x; font="SimSun"), ["直接求解", "所提算法", "混合指标"]);
dclr = cV[4:-1:2];

f = Figure(; size = (800, 600));
# only the upper triangle will be transposed, hence leave it to the end
ax11 = Axis(f[1,1]; ylabel = dla[1], ylabelcolor = dclr[1], yticklabelcolor = dclr[1], ytickcolor = dclr[1], xgridvisible=false, ygridvisible=false);
ax21 = Axis(f[2,1]; ylabel = dla[2], ylabelcolor = dclr[2], xgridvisible=false, ygridvisible=false);
ax31 = Axis(f[3,1]; ylabel = dla[3], xlabel = dla[1], ylabelcolor = dclr[3], xlabelcolor = dclr[1], xgridvisible=false, ygridvisible=false);
ax32 = Axis(f[3,2]; xlabel = dla[2], xlabelcolor = dclr[2], xgridvisible=false, ygridvisible=false);
ax33 = Axis(f[3,3]; xlabel = dla[3], xlabelcolor = dclr[3], yticklabelcolor = dclr[3], ytickcolor = dclr[3], xgridvisible=false, ygridvisible=false);
# no labels
ax22 = Axis(f[2,2]; yticklabelcolor = dclr[2], ytickcolor = dclr[2], xgridvisible=false, ygridvisible=false);
# upper triangle
ax12 = Axis(f[1,2]; title = tiTle, titlegap = 8.0, xgridvisible=false, ygridvisible=false);
ax13 = Axis(f[1,3]; xgridvisible=false, ygridvisible=false);
ax23 = Axis(f[2,3]; xgridvisible=false, ygridvisible=false);
hist!(ax11, da[1]; color = dclr[1], bins = 30);
hist!(ax22, da[2]; color = dclr[2], bins = 30);
hist!(ax33, da[3]; color = dclr[3], bins = 30);
scatterfit!(ax21, da[1], da[2]);
hist2d!(ax12, da[2], da[1]);
scatterfit!(ax31, da[1], da[3]);
hist2d!(ax13, da[3], da[1]);
scatterfit!(ax32, da[2], da[3]);
hist2d!(ax23, da[3], da[2]);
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
