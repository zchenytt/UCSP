getw01(w1,e1) = (t=max(maximum(w1), maximum(e1)); (w1/t, e1/t));
import JLD2
d = JLD2.load("wind3_dataset.jld2");
w1, w2, w3, e1, e2, e3 = d["w1"], d["w2"], d["w3"], d["e1"], d["e2"], d["e3"];
using GLMakie
f = Figure();
lt, le = length(w1), length(e1);
w1, e1 = getw01(w1,e1);
w2, e2 = getw01(w2,e2);
w3, e3 = getw01(w3,e3);
txs, exs = range(0; length=lt), range(lt; length=le)
c1, c2, c3 = :deepskyblue2, :green1, :tomato1
c4, c5, c6 = :blue, :green, :red3
l1, l2, l3 = :dot, :dash, :solid
mt, me = :star4, :xcross
ax = Axis(f[1,1]; xticks = ([0,95,671,lt,lt+le-1],["Sept 25th 00:00","day","week","Oct 25th 00:00","Oct 29th 23:45"]), 
title = "15min-resolution joint wind generation of 3 wind farms (QiFeng/XiMeng/QingShuiHe) in Inner Mongolia in 2020; split into fit/test intervals",
xlabel = "time periods", ylabel = "W/Wmax");
scatterlines!(ax, txs, w1; marker = mt,linestyle = l1,color = c1);
scatterlines!(ax, txs, w2; marker = mt,linestyle = l2,color = c2);
scatterlines!(ax, txs, w3; marker = mt,linestyle = l3,color = c3);
scatterlines!(ax, exs, e1; marker = me,linestyle = l1,color = c4);
scatterlines!(ax, exs, e2; marker = me,linestyle = l2,color = c5);
scatterlines!(ax, exs, e3; marker = me,linestyle = l3,color = c6);
f

# Chinese PhD Word version
getw01(w1,e1) = (t=max(maximum(w1), maximum(e1)); (w1/t, e1/t));
import JLD2
d = JLD2.load("wind3_dataset.jld2");
w1, w2, w3, e1, e2, e3 = d["w1"], d["w2"], d["w3"], d["e1"], d["e2"], d["e3"];
using CairoMakie
Makie.update_theme!(
    fonts = (
        regular = "Times New Roman",
        bold = "Times New Roman Bold",
        italic = "Times New Roman Italic",
        bold_italic = "Times New Roman Bold Italic",
    )
)

f = Figure(size = (1000, 400));
lt, le = length(w1), length(e1);
w1, e1 = getw01(w1,e1);
w2, e2 = getw01(w2,e2);
w3, e3 = getw01(w3,e3);
txs, exs = range(0; length=lt), range(lt; length=le)
c1, c2, c3 = :deepskyblue2, :green1, :tomato1
c4, c5, c6 = :blue, :green, :red3
l1, l2, l3 = :dot, :dash, :solid
mt, me = :star4, :xcross

xl = rich("时间轴"; font = "SimSun");
ylb = rich("风电出力与其相应最大值的比值"; font = "SimSun");
title = rich("2020年内蒙古三处不同区域的风电场（蓝、绿、红）15分钟级联合风电归一化出力曲线（左侧浅色部分用于训练，右侧深色部分用于测试）"; font = "SimSun");

jiuyue = rich("9月25日0时"; font = "SimSun");
week = rich("1周后"; font = "SimSun");
shiyue1 = rich("10月25日0时"; font = "SimSun");
shiyue2 = rich("10月29日23时45分"; font = "SimSun");
ax = Axis(f[1,1]; xgridvisible=false, ygridvisible=false, xticks = ([0,671,lt,lt+le-1],[jiuyue,week,shiyue1,shiyue2]),
title = title,
xlabel = xl, ylabel = ylb);
scatterlines!(ax, txs, w1; marker = mt,linestyle = l1,color = c1);
scatterlines!(ax, txs, w2; marker = mt,linestyle = l2,color = c2);
scatterlines!(ax, txs, w3; marker = mt,linestyle = l3,color = c3);
scatterlines!(ax, exs, e1; marker = me,linestyle = l1,color = c4);
scatterlines!(ax, exs, e2; marker = me,linestyle = l2,color = c5);
scatterlines!(ax, exs, e3; marker = me,linestyle = l3,color = c6);
f

