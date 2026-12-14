# Small, dependency-free SVG writer for the three panels in sine.jl.
# Panel bounds are in data coordinates. SVG's vertical axis points down.
struct Panel
    x::Int
    y::Int
    width::Int
    height::Int
    xmin::Float64
    xmax::Float64
    ymin::Float64
    ymax::Float64
end

px(p, x) = p.x + p.width * (x - p.xmin) / (p.xmax - p.xmin)
py(p, y) = p.y + p.height * (p.ymax - y) / (p.ymax - p.ymin)

function label(io, x, y, text; size=16, color="#375269", weight=400, align="start")
    println(io, """<text x="$x" y="$y" fill="$color" text-anchor="$align" font-size="$size" font-weight="$weight">$text</text>""")
end

function line(io, x1, y1, x2, y2; color="#dce5ec", width=1, dash="none")
    println(io, """<path d="M$x1 $y1 L$x2 $y2" stroke="$color" stroke-width="$width" stroke-dasharray="$dash"/>""")
end

function axes!(io, p, xticks, yticks, xlabel)
    for t in xticks
        x = px(p, t)
        line(io, x, p.y, x, p.y+p.height)
        label(io, x, p.y+p.height+23, t; align="middle")
    end
    for t in yticks
        y = py(p, t)
        line(io, p.x, y, p.x+p.width, y)
        label(io, p.x-14, y+5, t; align="end")
    end
    label(io, p.x+p.width/2, p.y+p.height+50, xlabel; align="middle", weight=600)
end

function curve(io, p, xy, color)
    print(io, """<polyline stroke="$color" stroke-width="3.2" stroke-linejoin="round" fill="none" points=\"""")
    for (x,y) in xy
        @printf(io, "%.2f,%.2f ", px(p, x), py(p, y))
    end
    println(io, "\"/>")
end

function events(io, p, data)
    # Merge overlapping markers within a one-pixel cell. Draw short strokes
    # with round caps to keep the vector figure compact on GitHub.
    println(io, """<g stroke="#065c69" stroke-width="1.7" stroke-linecap="round" stroke-opacity=".76">""")
    for row in data
        x = round(Int, px(p, row.τ))
        ys = sort!(unique(round.(Int, py.(Ref(p), row.values))))
        isempty(ys) && continue
        print(io, """<path transform="translate($x 0)" d=\"""")
        for y in ys
            print(io, "M0 ", y, "h.1")
        end
        println(io, "\"/>")
    end
    println(io, "</g>")
end

function draw_figures(dir, branch, trace, turns)
    open(joinpath(dir, "sine.svg"), "w") do io
        println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="1160" height="842" viewBox="0 0 1160 842">
        <title>Dynamics of delayed sine feedback</title>
        <desc>Local maxima spread into bands as delay increases. The period-four branch has a transverse multiplier crossing one near 3.89.</desc>
        <rect width="1160" height="842" fill="#ffffff"/>
        <g font-family="Arial, sans-serif">""")
        label(io, 72, 43, "Turning points under delayed sine feedback"; size=27, weight=700, color="#112d43")
        label(io, 72, 74, "Displacement  x(t) − x(t − τ)  at local maxima"; size=18)
        label(io, 1100, 74, "501 delays   /   degree 36"; align="end", color="#087471")
        p = Panel(72, 97, 1028, 330, 4.6, 5.6, -6, 6)
        axes!(io, p, 4.6:0.1:5.6, -6:2:6, "Delay  τ")
        events(io, p, turns)

        line(io, 70, 505, 1100, 505)
        label(io, 72, 546, "One cycle at τ = 2"; size=22, weight=700, color="#112d43")
        label(io, 72, 574, "History value  x(t)"; size=17)
        q = Panel(72, 600, 441, 172, 0, 4, -1.6, 1.6)
        axes!(io, q, 0:4, [-1,0,1], "Elapsed delays")
        curve(io, q, trace, "#087471")

        label(io, 641, 546, "Stability of the four-step orbit"; size=22, weight=700, color="#112d43")
        label(io, 641, 574, "Largest transverse multiplier modulus"; size=17)
        r = Panel(641, 600, 459, 172, 1.6, 5.6, 0, 1.3)
        axes!(io, r, 2:5, [0, 0.5, 1], "Delay  τ")
        line(io, r.x, py(r,1), r.x+r.width, py(r,1); color="#ad573b", width=1.7, dash="6 5")
        curve(io, r, [(a.τ, a.transverse) for a in branch], "#184b79")
        j = findfirst(a -> a.transverse > 1, branch)
        a, b = branch[j-1], branch[j]
        x = px(r, (a.τ + b.τ)/2)
        y = py(r, 1)
        println(io, """<circle cx="$x" cy="$y" r="5" fill="#ba4f24"/>""")
        label(io, x+7, y+33, @sprintf("τ ≈ %.2f", (a.τ+b.τ)/2); weight=600, color="#9d401b")
        println(io, "</g></svg>")
    end
end
