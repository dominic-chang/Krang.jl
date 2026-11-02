module KrangKernelAbstractionsExt

# Note: Fusing pixel construction and ray-tracing one kernel does not finish compiling on Metal 
using Krang
using KernelAbstractions
using Adapt: adapt

const KA = KernelAbstractions

function _coord_vector(num, lo, hi, res)
    arr = similar(num, eltype(num), res)
    copyto!(arr, collect(range(lo, hi, length = res)))
    return arr
end

##----------------------------------------------------------------------------------------
# Screen construction
##----------------------------------------------------------------------------------------

@kernel function _fill_intensity_screen!(
    α,
    β,
    r1,
    r2,
    r3,
    r4,
    I0_inf,
    total_mino_time,
    Gθo,
    Gθhat,
    ηm,
    λm,
    @Const(αvals),
    @Const(βvals),
    met,
    θo,
)
    i, j = @index(Global, NTuple)
    @inbounds a, b = αvals[i], βvals[j]
    pix = Krang.IntensityPixel(met, a, b, θo)
    @inbounds begin
        α[i, j] = a
        β[i, j] = b
        r1[i, j], r2[i, j], r3[i, j], r4[i, j] = Krang.roots(pix)
        I0_inf[i, j] = Krang.I0_inf(pix)
        total_mino_time[i, j] = Krang.total_mino_time(pix)
        Gθo[i, j], Gθhat[i, j] = Krang.absGθo_Gθhat(pix)
        ηm[i, j] = Krang.η(pix)
        λm[i, j] = Krang.λ(pix)
    end
end

"""
    IntensityScreen(met::Kerr{T}, αmin, αmax, βmin, βmax, θo, res, A) where {T}

Build a fast-light screen with a `KernelAbstractions` kernel, storing each cached invariant in
an array of type `A` (e.g. `Matrix`, `MtlMatrix`, `CuMatrix`). The backend is taken from `A`,
and the result is numerically identical to the serial `src/` constructor.
"""
function Krang.IntensityScreen(
    met::Krang.Kerr{T},
    αmin,
    αmax,
    βmin,
    βmax,
    θo,
    res,
    A,
) where {T}
    real_field() = A(Matrix{T}(undef, res, res))
    cplx_field() = A(Matrix{Complex{T}}(undef, res, res))

    α, β = real_field(), real_field()
    I0_inf, total_mino_time = real_field(), real_field()
    Gθo, Gθhat = real_field(), real_field()
    ηm, λm = real_field(), real_field()
    r1, r2, r3, r4 = cplx_field(), cplx_field(), cplx_field(), cplx_field()

    αvals = _coord_vector(α, T(αmin), T(αmax), res)
    βvals = _coord_vector(α, T(βmin), T(βmax), res)

    backend = KA.get_backend(α)
    _fill_intensity_screen!(backend)(
        α,
        β,
        r1,
        r2,
        r3,
        r4,
        I0_inf,
        total_mino_time,
        Gθo,
        Gθhat,
        ηm,
        λm,
        αvals,
        βvals,
        met,
        T(θo);
        ndrange = (res, res),
    )
    KA.synchronize(backend)

    return Krang.IntensityScreen(
        (T(αmin), T(αmax)),
        (T(βmin), T(βmax)),
        met,
        T(θo),
        α,
        β,
        r1,
        r2,
        r3,
        r4,
        I0_inf,
        total_mino_time,
        Gθo,
        Gθhat,
        ηm,
        λm,
    )
end

"""
    IntensityCamera(met::Kerr{T}, θo, αmin, αmax, βmin, βmax, res, A) where {T}

Camera whose screen is built by the kernel above and left in `A`-typed arrays, so a render can
run on that device without the screen ever touching host memory.
"""
Krang.IntensityCamera(
    met::Krang.Kerr{T},
    θo,
    αmin,
    αmax,
    βmin,
    βmax,
    res::Int,
    A,
) where {T} = Krang.IntensityCamera(
    met,
    Krang.IntensityScreen(met, αmin, αmax, βmin, βmax, θo, res, A),
    T(θo),
)

@kernel function _fill_slow_light_screen!(
    α,
    β,
    r1,
    r2,
    r3,
    r4,
    I0_inf,
    total_mino_time,
    Iϕ_inf,
    It_inf,
    I1,
    I2,
    Ip,
    Im,
    Gθo,
    Gθhat,
    Gϕo,
    Gϕhat,
    Gto,
    Gthat,
    ηm,
    λm,
    @Const(αvals),
    @Const(βvals),
    met,
    θo,
)
    i, j = @index(Global, NTuple)
    @inbounds a, b = αvals[i], βvals[j]
    pix = Krang.SlowLightIntensityPixel(met, a, b, θo)
    @inbounds begin
        α[i, j] = a
        β[i, j] = b
        r1[i, j], r2[i, j], r3[i, j], r4[i, j] = Krang.roots(pix)
        I0_inf[i, j] = Krang.I0_inf(pix)
        total_mino_time[i, j] = Krang.total_mino_time(pix)
        Iϕ_inf[i, j] = pix.Iϕ_inf
        It_inf[i, j] = pix.It_inf
        I1[i, j] = pix.I1_inf_m_I0_terms
        I2[i, j] = pix.I2_inf_m_I0_terms
        Ip[i, j] = pix.Ip_inf_m_I0_terms
        Im[i, j] = pix.Im_inf_m_I0_terms
        Gθo[i, j], Gθhat[i, j] = pix.absGθo_Gθhat
        Gϕo[i, j], Gϕhat[i, j] = pix.absGϕo_Gϕhat
        Gto[i, j], Gthat[i, j] = pix.absGto_Gthat
        ηm[i, j] = Krang.η(pix)
        λm[i, j] = Krang.λ(pix)
    end
end

"""
    SlowLightIntensityScreen(met::Kerr{T}, αmin, αmax, βmin, βmax, θo, res, A) where {T}

Slow-light counterpart of the [`IntensityScreen`](@ref) kernel constructor.

!!! warning "Metal"
    This does not finish compilation on Metal.
"""
function Krang.SlowLightIntensityScreen(
    met::Krang.Kerr{T},
    αmin,
    αmax,
    βmin,
    βmax,
    θo,
    res,
    A,
) where {T}
    real_field() = A(Matrix{T}(undef, res, res))
    cplx_field() = A(Matrix{Complex{T}}(undef, res, res))

    α, β = real_field(), real_field()
    I0_inf, total_mino_time = real_field(), real_field()
    Iϕ_inf, It_inf = real_field(), real_field()
    I1, I2, Ip, Im = real_field(), real_field(), real_field(), real_field()
    Gθo, Gθhat = real_field(), real_field()
    Gϕo, Gϕhat = real_field(), real_field()
    Gto, Gthat = real_field(), real_field()
    ηm, λm = real_field(), real_field()
    r1, r2, r3, r4 = cplx_field(), cplx_field(), cplx_field(), cplx_field()

    αvals = _coord_vector(α, T(αmin), T(αmax), res)
    βvals = _coord_vector(α, T(βmin), T(βmax), res)

    backend = KA.get_backend(α)
    _fill_slow_light_screen!(backend)(
        α,
        β,
        r1,
        r2,
        r3,
        r4,
        I0_inf,
        total_mino_time,
        Iϕ_inf,
        It_inf,
        I1,
        I2,
        Ip,
        Im,
        Gθo,
        Gθhat,
        Gϕo,
        Gϕhat,
        Gto,
        Gthat,
        ηm,
        λm,
        αvals,
        βvals,
        met,
        T(θo);
        ndrange = (res, res),
    )
    KA.synchronize(backend)

    return Krang.SlowLightIntensityScreen(
        (T(αmin), T(αmax)),
        (T(βmin), T(βmax)),
        met,
        T(θo),
        α,
        β,
        r1,
        r2,
        r3,
        r4,
        I0_inf,
        total_mino_time,
        Iϕ_inf,
        It_inf,
        I1,
        I2,
        Ip,
        Im,
        Gθo,
        Gθhat,
        Gϕo,
        Gϕhat,
        Gto,
        Gthat,
        ηm,
        λm,
    )
end


##----------------------------------------------------------------------------------------
# Emission coordinates
##----------------------------------------------------------------------------------------

# Both emission kernels are CPU-only in practice: neither finishes compiling on Metal (still
# running after 15 min at `res = 4`), including the fast-light one. `emission_coordinates`
# inlines `emission_inclination`, `emission_radius` and the angular integrals into a single
# kernel, which is far more code than the screen-fill kernels that do compile -- the same wall
# `metal_hang.jl` documents. They are correct and threaded on `CPU()`.
#
# `τ` may be one Mino time for the whole screen or one per pixel. Per-pixel is the common case,
# since the usable range of `τ` is bounded by each ray's own `total_mino_time`.
@inline _τ_at(τ::Number, i, j) = τ
@inline _τ_at(τ::AbstractMatrix, i, j) = @inbounds τ[i, j]

@kernel function _emission_coordinates!(coords, pixels, τ)
    i, j = @index(Global, NTuple)
    @inbounds begin
        c = Krang.emission_coordinates(pixels[i, j], _τ_at(τ, i, j))
        coords[1, i, j] = c[1]
        coords[2, i, j] = c[2]
        coords[3, i, j] = c[3]
        coords[4, i, j] = c[4]
    end
end

@kernel function _emission_coordinates_fast_light!(coords, pixels, τ)
    i, j = @index(Global, NTuple)
    @inbounds begin
        c = Krang.emission_coordinates_fast_light(pixels[i, j], _τ_at(τ, i, j))
        coords[1, i, j] = c[1]
        coords[2, i, j] = c[2]
        coords[3, i, j] = c[3]
    end
end

function _launch_emission!(kernel, ncoord, coords, camera, τ, backend)
    pixels = camera.screen.pixels
    size(coords, 1) >= ncoord || throw(
        DimensionMismatch("coords needs $ncoord leading slots, got $(size(coords, 1))"),
    )
    (size(coords, 2), size(coords, 3)) == size(pixels) || throw(
        DimensionMismatch("coords is $(size(coords)) but the screen is $(size(pixels))"),
    )
    τ isa Number ||
        size(τ) == size(pixels) ||
        throw(DimensionMismatch("τ is $(size(τ)) but the screen is $(size(pixels))"))

    kernel(backend)(
        coords,
        adapt(backend, pixels),
        adapt(backend, τ);
        ndrange = size(pixels),
    )
    KA.synchronize(backend)
    return coords
end

"""
    emission_coordinates!(coords, camera::AbstractCamera, τ[, backend])

Fill `coords[1:4, i, j]` with the emission `(t, r, θ, ϕ)` of every pixel, with one thread per
pixel. `τ` is either a single Mino time or one per pixel.

Without `backend` the backend is taken from `coords`. Note that a plain `Array` dispatches to
the serial method in `src/` instead, which is more specific -- pass `CPU()` explicitly to run
the threaded kernel over host memory.

Needs the slow-light cache, so `camera` must be a `SlowLightIntensityCamera`; see
[`emission_coordinates_fast_light!`](@ref) otherwise.

!!! warning "Metal"
    This kernel does not finish compiling on Metal, and neither does the fast-light variant.
    Use `CPU()`.
"""
Krang.emission_coordinates!(
    coords::AbstractArray{<:Any,3},
    camera::Krang.AbstractCamera,
    τ,
) = _launch_emission!(_emission_coordinates!, 4, coords, camera, τ, KA.get_backend(coords))

Krang.emission_coordinates!(
    coords::AbstractArray{<:Any,3},
    camera::Krang.AbstractCamera,
    τ,
    backend::KA.Backend,
) = _launch_emission!(_emission_coordinates!, 4, coords, camera, τ, backend)

"""
    emission_coordinates_fast_light!(coords, camera::AbstractCamera, τ[, backend])

Fast-light counterpart of [`emission_coordinates!`](@ref): fills `coords[1:3, i, j]` with
`(r, θ, ϕ)`. Needs only the fast-light cache, so it works off an `IntensityCamera`.
"""
Krang.emission_coordinates_fast_light!(
    coords::AbstractArray{<:Any,3},
    camera::Krang.AbstractCamera,
    τ,
) = _launch_emission!(
    _emission_coordinates_fast_light!,
    3,
    coords,
    camera,
    τ,
    KA.get_backend(coords),
)

Krang.emission_coordinates_fast_light!(
    coords::AbstractArray{<:Any,3},
    camera::Krang.AbstractCamera,
    τ,
    backend::KA.Backend,
) = _launch_emission!(_emission_coordinates_fast_light!, 3, coords, camera, τ, backend)

##----------------------------------------------------------------------------------------
# Rendering
##----------------------------------------------------------------------------------------

# `pixels` is the lazy `*PixelArray` view, so each thread materialises its own pixel from the
# screen's field arrays. The view is not a device array and so cannot have Metal annotation.
@kernel function _render_screen!(store, pixels, scene)
    I = @index(Global, Cartesian)
    @inbounds store[I] = Krang.render(pixels[I], scene)
end

"""
    render!(store, camera::AbstractCamera, scene::Scene)

Render `scene` through `camera` into `store` with a `KernelAbstractions` kernel. The backend is
taken from `store`, so a `Matrix` runs on CPU threads and a device array runs on that device.
The camera's screen and the scene are `adapt`ed to the backend, which means an on-device screen
(see the kernel [`IntensityScreen`](@ref) constructor) is used in place rather than copied.

Each thread owns one pixel and loops over the whole scene, so meshes stay in registers.
"""
function Krang.render!(
    store::AbstractMatrix,
    camera::Krang.AbstractCamera,
    scene::Krang.Scene,
)
    pixels = camera.screen.pixels
    size(store) == size(pixels) || throw(
        DimensionMismatch("store is $(size(store)) but the screen is $(size(pixels))"),
    )
    backend = KA.get_backend(store)
    _render_screen!(backend)(
        store,
        adapt(backend, pixels),
        adapt(backend, scene);
        ndrange = size(store),
    )
    KA.synchronize(backend)
    return store
end

end # module
