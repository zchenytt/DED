using CairoMakie
Makie.update_theme!(
    fonts = (
        regular = "Times New Roman",
        bold = "Times New Roman Bold",
        italic = "Times New Roman Italic",
        bold_italic = "Times New Roman Bold Italic",
    )
)
(;m, s1, s7) = (m = [0.231413265, 0.23161598500000002, 62.28634344300001, 62.286647478000006, 78.015449762, 78.015700474, 78.02231190500001, 78.022496574, 78.077536056, 78.07782300000001, 78.109373906, 78.109624248, 93.434841125, 93.436305104, 93.442130918, 93.44232140700001, 93.52923829000001, 93.529491072, 93.647763201, 93.648013653, 108.88709360700001, 108.887306447, 108.89450619600001, 108.894708836, 108.960231511, 108.96047061200001, 109.08322879100001, 109.083451521, 124.340862599, 124.341084639, 124.39987134600001, 124.400126188, 124.521936951, 124.522194803, 124.62007138000001, 124.62035839400001, 139.77695638100002, 139.77721845300002, 139.84183952400002, 139.842132928, 139.96415356900002, 139.964435892, 140.013568714, 140.013870169, 186.40071660200002, 186.401074829, 197.976784256, 197.977034008, 201.692595624, 201.69289847800002, 201.92960435700002, 201.92991200100002], s1 = [0.23161608500000003, 15.860381879, 108.96020558900001, 124.521878638, 170.706910372, 186.16015593], s7 = [15.869881667000001, 31.356787049, 78.022303865, 93.442107667, 139.776933809, 155.25575294, 186.400692211, 201.929555574])
function plot1seg(ax,s,e,h,c)
    lines!(ax, [s,s], [h-1,h]; color = c)
    lines!(ax, [s,e], [h,h-1]; color = c)
end
function plot_brac(ax, v, h, c)
    i = 1
    while i < length(v)
        plot1seg(ax, v[i], v[i+1], h, c)
        i += 2
    end
end
yla = rich("闲/忙"; font="SimSun")
xla = rich(rich("时间轴（墙钟时间）"; font="SimSun"), "/s")
f = Figure(size=(550,200), figure_padding = 0.9);
ax = Axis(f[1, 1], ylabel=yla, xlabel=xla, yticksvisible=false, yticklabelsvisible=false, xgridvisible = false,ygridvisible = false)
plot_brac(ax, m, 3., :tomato)
plot_brac(ax, s1, 2., :cyan)
plot_brac(ax, s7, 1., :navy)
save("halfNtimes.pdf", f)




# 物理调度结果, under S = 15, Threads=(15,1)
wp1 = [6.96234, 5.45377, 4.62335, 4.50068, 6.50659, 5.48422, 6.87936, 5.28837, 6.13483, 7.11946, 6.22411, 6.23323, 5.03193]
etot1 = [27.5632, 27.9226, 27.4145, 24.8379, 29.1255, 32.2184, 31.4182, 26.7776, 29.3665, 28.935, 27.622, 28.2895, 30.2486, 25.0718]
wp4 = [6.962341476902308, 6.2157556670290095, 7.390826553575782, 6.320926235404665, 6.686195634766926, 6.524409316317765, 8.265604187210092, 6.782844489905771, 6.714883201812596, 5.20133747526813, 7.015913648258623, 4.613733207475701, 3.8179006384263388]
etot4 = [27.56324, 27.922647153915513, 29.030107443068864, 27.636590537228653, 32.43395885462526, 33.96016878197916, 30.544900692785646, 30.685212542783916, 34.59910530245762, 34.4827570373597, 29.542078141342046, 27.154820268889875, 29.431259630512184, 25.01475362634204]
function plot1scene(axw, axe, etot, wp, c, ma)
    lines!(axe, range(-1; length=14), etot; color = c, linewidth=0.1)
    scatter!(axe, range(-1; length=14), etot; color = c, marker = ma)
    lines!(axw, [-1, 0], [wp[1], wp[1]]; color = :white)
    lines!(axw, 0:12, wp; color = c, linewidth=0.1)
    scatter!(axw, 0:12, wp; color = c, marker = ma)
end
yl1 = rich("风电功率/百"; font="SimSun");
yl2 = rich("储电量/百"; font="SimSun");
xla = rich("时段"; font="SimSun");
f = Figure(size=(550,280), figure_padding = 0.9);
axw = Axis(f[1, 1], ylabel=rich(yl1,"MW"), xticksvisible=false, xticklabelsvisible=false, xgridvisible = false,ygridvisible = false)
axe = Axis(f[2, 1], ylabel=rich(yl2,"MWh"), xlabel=xla, xticks=-1:1:12, xgridvisible = false,ygridvisible = false)
plot1scene(axw, axe, etot1, wp1, :navy, :circle)
plot1scene(axw, axe, etot4, wp4, :blue, :star5)
save("physics.svg", f)
