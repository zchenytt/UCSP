# residential, commercial, industrial: 2 curves per type
import JLD2
Dct = JLD2.load("r1r2c1c2i1i2.jld2");
(r1, r2, c1, c2, i1, i2) = first(Dct).second;

using CairoMakie
Makie.update_theme!(
    fonts = (
        regular = "Times New Roman",
        bold = "Times New Roman Bold",
        italic = "Times New Roman Italic",
        bold_italic = "Times New Roman Bold Italic",
    )
)
tt = rich("六种人工合成的小时级负荷曲线在连续三周上的形态（横轴为共用； R=住宅, C=商业, I=工业）"; font="SimSun")
ylb = rich("用电功率与其相应最大值的比值"; font="SimSun")
f = Figure(size = (800, 560));
ax = Axis(f[1,1]; title = tt, ylabel=ylb, xticklabelsvisible=false, xgridvisible=false, ygridvisible=false);
ax2 = Axis(f[2,1]; ylabel=ylb, xlabel=rich("小时数索引/h"; font="SimSun"), xgridvisible=false, ygridvisible=false);
ts = range(0; length = length(r1));
scatterlines!(ax, ts, r1; linestyle = :dot, color = :blue, label = "R1");
scatterlines!(ax, ts, c1; linestyle = :dash, color = :green, label = "C1");
scatterlines!(ax, ts, i1; linestyle = :solid, color = :tomato, label = "I1");
scatterlines!(ax2, ts, r2; linestyle = :dot, color = :blue, label = "R2");
scatterlines!(ax2, ts, c2; linestyle = :dash, color = :green, label = "C2");
scatterlines!(ax2, ts, i2; linestyle = :solid, color = :tomato, label = "I2");
axislegend(ax, position = :lb)
axislegend(ax2, position = :lb)
f
