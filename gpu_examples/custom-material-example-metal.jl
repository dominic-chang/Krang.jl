# # Rendering an Image on Metal with KernelAbstractions
# Metal version of `examples/custom-material-example.jl`. The screen is built on the GPU by a
# `KernelAbstractions` kernel and the render runs as a second kernel over it, so the pixel cache
# never touches host memory.
#
# The two-kernel split is required, not stylistic: fusing pixel construction into the render
# kernel does not finish compiling on Metal. Building the cache in one launch and consuming it
# in another is what makes this work, and it is also how a screen is meant to be used -- the
# cache is paid once and queried for every frame after.

using Krang
using KernelAbstractions
using Metal
import CairoMakie as CMk

# ## Defining the material
# Materials are functors. This one ray traces the redshift seen by a zero angular momentum
# observer (ZAMO) on a cone, for one sub-image.
#
# Unlike the CPU version, the metric and inclination are *fields* rather than globals captured
# from the enclosing scope. A captured `Float64` global would both deoptimise the kernel and
# drag a double into it, which Metal cannot compile.
struct ZAMORedshifts{N,T} <: Krang.AbstractMaterial
    subimgs::NTuple{N,Int}
    metric::Krang.Kerr{T}
    θo::T
    rmin::T
    rmax::T
end

Krang.lightTrait(::ZAMORedshifts) = Krang.FastLightTrait()
Krang.symmetryTrait(::ZAMORedshifts) = Krang.AxisymmetricTrait()

function (m::ZAMORedshifts{N,T})(
    pix::Krang.AbstractPixel,
    intersection::Krang.Intersection,
) where {N,T}
    (; rs, θs, νr, νθ) = intersection
    α, β = Krang.screen_coordinate(pix)

    ## Outside the truncation radii the cone is not there; returning zero keeps the branch
    ## free of control flow the GPU would have to diverge on.
    (rs < m.rmin || rs > m.rmax) && return zero(T)

    ηtemp = η(m.metric, α, β, m.θo)
    λtemp = λ(m.metric, α, m.θo)
    curr_p_bl_d = p_bl_d(m.metric, rs, θs, ηtemp, λtemp, νr, νθ)

    curr_p_bl_u = metric_uu(m.metric, rs, θs) * curr_p_bl_d
    p_zamo_u = jac_zamo_u_bl_d(m.metric, rs, θs, curr_p_bl_u)
    redshift = inv(p_zamo_u[1])

    ## `eps()` would be a Float64 literal; `eps(T)` keeps the kernel single precision.
    return max(redshift, eps(T))
end

# ## Setting the scene
# Every constant is `Float32`. Note that `75 * π / 180` would be `Float64` (an `Int` times an
# irrational), while `75.0f0 * π / 180` stays single precision.
metric = Krang.Kerr(0.99f0);
θo = 17.0f0 * π / 180;
ρmax = 15.0f0;
rmin = Krang.horizon(metric);
rmax = 10.0f0;
n = 1;                       # sub-image to ray trace
sze = 400;                   # screen resolution

# ## Building the camera on the GPU
# Passing the array type as the last argument routes screen construction through the
# `KernelAbstractions` kernel and leaves every cached invariant in `MtlArray`s.
camera = Krang.IntensityCamera(metric, θo, -ρmax, ρmax, -ρmax, ρmax, sze, MtlMatrix);

material = ZAMORedshifts((n,), metric, θo, rmin, rmax)
mesh = Krang.Mesh(Krang.ConeGeometry(75.0f0 * π / 180), material)
scene = Krang.Scene((mesh,))

# ## Rendering
# `render!` takes its backend from the store, so a `MtlArray` store runs the render on the GPU.
# One thread owns one pixel and loops the scene, which keeps the per-thread branching in the
# geodesic kernels -- a vectorised backend would have to evaluate every branch and select.
store = MtlArray(zeros(Float32, sze, sze))
Krang.render!(store, camera, scene)
redshifts = Array(store)

# ## Checking the result against the CPU
# The algorithms are written for `Float64`, so single precision costs a few digits. Compare
# against a host render before trusting a GPU image.
cpu_camera = Krang.IntensityCamera(metric, θo, -ρmax, ρmax, -ρmax, ρmax, sze);
cpu_redshifts = render(cpu_camera, scene)
@info "max |GPU - CPU|" maximum(abs, redshifts .- cpu_redshifts)

# ## Plotting
theme = CMk.Theme(
    Axis = (
        xticksvisible = false,
        xticklabelsvisible = false,
        yticksvisible = false,
        yticklabelsvisible = false,
        aspect = 1,
    ),
    Heatmap = (rasterize = true,),
)
CMk.set_theme!(merge(theme, CMk.theme_latexfonts()))

fig = CMk.Figure(size = (500, 400));
ax = CMk.Axis(fig[1, 1], title = "n=$n ZAMO redshift (Metal)")
hm = CMk.heatmap!(ax, redshifts, colormap = :afmhot)
CMk.Colorbar(fig[1, 2], hm)
CMk.save("redshift-metal.png", fig)
fig
