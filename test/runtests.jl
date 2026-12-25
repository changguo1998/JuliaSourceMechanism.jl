using Dates
using JuliaSourceMechanism
using LinearAlgebra
using SeisTools
using SHA
using Test

const JSM = JuliaSourceMechanism
const GMod = JuliaSourceMechanism.Green
const DP = SeisTools.DataProcess

function make_test_sac_header(
    ref::DateTime,
    b::Real;
    npts::Integer = 4000,
    delta::Real = 0.1,
    o::Real = 0.0,
    a::Real = 20.0,
    t0::Real = 40.0,
    stnm::String = "STA",
    cmp::String = "BHZ",
    idep::String = "IDISP",
)
    return SeisTools.SAC.emptyheader(
        nzyear = year(ref),
        nzjday = dayofyear(ref),
        nzhour = hour(ref),
        nzmin = minute(ref),
        nzsec = second(ref),
        nzmsec = millisecond(ref),
        nvhdr = 6,
        npts = Int(npts),
        delta = delta,
        b = b,
        e = b + (npts - 1) * delta,
        o = o,
        a = a,
        t0 = t0,
        idep = idep,
        iztype = "IO",
        iftype = "ITIME",
        leven = true,
        knetwk = "SC",
        kstnm = stnm,
        kcmpnm = cmp,
        khole = "00",
        scale = 1.0,
        stla = 29.5,
        stlo = 102.5,
        evla = 29.28,
        evlo = 102.19,
        evdp = 10.0,
    )
end

function ref_deconv_waveforms(
    tg::Matrix{Float64},
    dt::Float64,
    tsource::Float64,
    risetime::Float64,
)
    npts = size(tg, 1)
    nfreq = round(Int, npts / 2)
    (s1, _) = GMod.sourcetimefunction_v(npts, nfreq, dt * npts, tsource, -2 * tsource, 1.0)
    stf_area = dt * sum(s1)
    S1 = GMod.fft(s1)
    s2 = GMod.gauss.((0.0:(npts-1)) .* dt, risetime)
    S2 = GMod.fft(s2)
    F = S1 .* conj.(S2) ./ max.(1e-5, abs2.(S2))
    tgc = copy(tg)
    DP.taper!(tgc)
    G = GMod.fft(tgc)
    for c in eachcol(G)
        c .*= F
    end
    GMod.ifft!(G)
    return (real.(G), stf_area)
end

function write_synthetic_gf!(
    s::Dict,
    env::Dict,
    tg::Matrix{Float64},
    dt::Float64;
    modeltype = "3D_COMPRESSED",
)
    meta = Dict{String,Any}(
        "modelname" => s["green_model"],
        "network" => s["network"],
        "station" => s["station"],
        "component" => s["component"],
        "depth" => Float64(env["algorithm"]["searchdepth"]),
        "dt" => dt,
        "amp" => 1.0e10,
        "risetime" => 1.0,
        "tp" => 10.0,
        "ts" => 20.0,
        "type" => modeltype,
    )
    (gfdir, gfname) = GMod.greenfilename(s, env)
    mkpath(gfdir)
    gfp = joinpath(gfdir, gfname)
    isfile(gfp) && rm(gfp)
    GMod.printgreenfile(gfp, meta, tg)
    return gfp
end

function make_green_env(
    dataroot::String,
    origintime::DateTime;
    depth = 10.0,
    trim_s = (0.0, 180.0),
)
    station = Dict{String,Any}(
        "network" => "SC",
        "station" => "STA",
        "component" => "Z",
        "meta_lat" => 29.5,
        "meta_lon" => 102.5,
        "meta_dt" => 0.1,
        "green_model" => "cvm2",
        "green_modeltype" => "3D_COMPRESSED",
        "green_tsource" => 1.0,
        "green_dt" => 0.2,
        "green_modelpath" => joinpath(dataroot, "nonexistent.bin"),
        "base_trim" => [origintime + Second(trim_s[1]), origintime + Second(trim_s[2])],
        "phases" => Dict{String,Any}[],
    )
    env = Dict{String,Any}(
        "dataroot" => dataroot,
        "algorithm" => Dict{String,Any}(
            "searchdepth" => depth,
            "weight" => [1.0, 0.3],
            "misfit" => ["XCorr", "Polarity"],
        ),
        "event" => Dict{String,Any}(
            "origintime" => origintime,
            "latitude" => 29.28,
            "longitude" => 102.19,
            "depth" => depth,
        ),
        "stations" => [station],
    )
    return (env, station)
end

@testset "_sac_start and parsesac time base" begin
    r = DateTime(2026, 11, 22, 6, 30, 5, 120)
    h0 = make_test_sac_header(r, 0.0)
    hm = make_test_sac_header(r, -60.0)
    hf = make_test_sac_header(r, -0.0004)
    hf2 = make_test_sac_header(r, -0.0006)
    @test JSM._sac_start(h0) == r
    @test JSM._sac_start(hm) == r - Second(60)
    @test JSM._sac_start(hf) == r
    @test JSM._sac_start(hf2) == r - Millisecond(1)

    mktempdir() do dir
        cases = ((r, 0.0, "S1"), (r, -60.0, "S2"), (r + Second(30), -12.5, "S3"))
        for (ref, b, st) in cases
            h = make_test_sac_header(ref, b; stnm = st)
            SeisTools.SAC.write(joinpath(dir, "$(st).SAC"), h, rand(Float32, 4000))
        end
        metas = JSM.parsesac(dir)
        @test length(metas) == 3
        by_st = Dict(m["station"] => m for m in metas)
        for (ref, b, st) in cases
            @test by_st[st]["meta_btime"] == ref + Millisecond(round(Int, 1000.0 * b))
        end
    end
end

@testset "loaddata! and preprocess! align by ref+B" begin
    r = DateTime(2026, 11, 22, 6, 30, 5)
    npts = 4000
    delta = 0.1
    marker_idx = 1201  # absolute time (r - 60 s) + 120 s = r + 60 s
    rawdata = [0.01 * sin(0.05 * i) for i = 1:npts]
    rawdata[marker_idx] = 50.0

    # All three cases have first sample at absolute time r - 60 s and origin at r,
    # but different header reference times and B offsets (including B = 0).
    cases = (
        (ref = r, b = -60.0, o = 0.0),
        (ref = r - Second(30), b = -30.0, o = 30.0),
        (ref = r - Second(60), b = 0.0, o = 60.0),
    )
    trim_bt = r - Second(30)
    expected_peak_in_trim =
        marker_idx -
        round(Int, (trim_bt - (r - Second(60))) / Millisecond(round(Int, delta * 1000)))

    records = Vector{Vector{Float64}}(undef, length(cases))
    for (idx, c) in enumerate(cases)
        mktempdir() do dir
            sacdir = joinpath(dir, "sac")
            mkpath(sacdir)
            fname = "SC.STA.00.BHZ.SAC.SAC.SAC"
            h = make_test_sac_header(c.ref, c.b; npts = npts, delta = delta, o = c.o)
            SeisTools.SAC.write(joinpath(sacdir, fname), h, Float32.(rawdata))
            ot = c.ref + Millisecond(round(Int, c.o * 1000.0))
            @test ot == r
            (env, s) = make_green_env(dir, ot; depth = 10.0, trim_s = (-30.0, 150.0))
            s["meta_file"] = fname
            write_synthetic_gf!(s, env, randn(2000, 6) .* 0.5, 0.2)
            JSM.loaddata!(env)
            @test s["base_begintime"] == trim_bt
            @test argmax(abs.(s["base_record"])) == expected_peak_in_trim
            records[idx] = copy(s["base_record"])
        end
    end
    for k = 2:length(records)
        @test records[1] ≈ records[k] rtol = 1e-12 atol = 1e-12
    end

    mktempdir() do dir
        sacdir = joinpath(dir, "sac")
        mkpath(sacdir)
        fname = "SC.STA.00.BHZ.SAC.SAC.SAC"
        h = make_test_sac_header(r, -60.0; npts = npts, delta = delta, o = 0.0)
        SeisTools.SAC.write(joinpath(sacdir, fname), h, Float32.(rawdata))
        (env, s) = make_green_env(dir, r; depth = 10.0, trim_s = (-30.0, 150.0))
        s["meta_file"] = fname
        write_synthetic_gf!(s, env, randn(2000, 6) .* 0.5, 0.2)
        @test !get(s, "_base_cached", false)
        JSM.preprocess!(env, Module[])
        @test s["_base_cached"] == true
        @test s["base_begintime"] == trim_bt
        @test argmax(abs.(s["base_record"])) == expected_peak_in_trim
        first_call = copy(s["base_record"])
        JSM.preprocess!(env, Module[])
        @test s["base_record"] == first_call
    end
end

@testset "cvm2 integration, non-cvm2 invariance and IDEP guard" begin
    ot = DateTime(2026, 11, 22, 6, 30, 5)
    dt = 0.2
    npts = 2000
    tg = zeros(npts, 6)
    for j = 1:6, i = 1:npts
        tg[i, j] = sin(0.017 * i * j + 0.3 * j) * exp(-((i - 300) / 120.0)^2) + 0.002 * j
    end
    (g_pre, stf_area) = ref_deconv_waveforms(tg, dt, 1.0, 1.0)
    g_int = GMod._integrate_to_displacement!(copy(g_pre), dt)

    # Pure integration law: first sample is orig*dt, first difference / dt recovers sample 2..end.
    dtol = 1e-10 * (maximum(abs, g_int) / dt)
    for j = 1:6
        @test g_int[1, j] == g_pre[1, j] * dt
        diff_rec = diff(g_int[:, j]) ./ dt
        ref_seg = g_pre[2:end, j]
        @test maximum(abs, diff_rec .- ref_seg) <= dtol
    end

    function load_with(model, modeltype, idep = nothing; trim_s = (0.0, 180.0))
        mktempdir() do dir
            (env, s) = make_green_env(dir, ot; depth = 12.0, trim_s = trim_s)
            s["green_model"] = model
            s["green_modeltype"] = modeltype
            s["green_dt"] = dt
            if idep !== nothing
                s["meta_idep"] = idep
            end
            gfp = write_synthetic_gf!(s, env, tg, dt; modeltype = modeltype)
            h_before = bytes2hex(SHA.sha256(read(gfp)))
            JSM.Green.load!(s, env)
            w1 = copy(s["green_fun"])
            h_after = bytes2hex(SHA.sha256(read(gfp)))
            JSM.Green.load!(s, env)
            return (w1, copy(s["green_fun"]), h_before, h_after, s["green_stf_area"])
        end
    end

    # Expected post-load arrays pass the integrated (or raw) full trace through the same resample!.
    expected_int = zeros(900, 6)
    expected_raw = zeros(900, 6)
    for j = 1:6
        DP.resample!(view(expected_int, :, j), g_int[1:900, j])
        DP.resample!(view(expected_raw, :, j), g_pre[1:900, j])
    end

    for idep in ("IDISP", nothing)
        (w1, w2, hb, ha, area) = load_with("cvm2", "3D_COMPRESSED", idep)
        @test hb == ha
        @test w1 == w2
        @test size(w1) == (900, 6)
        @test isapprox(area, stf_area; rtol = 1e-12)
        @test isapprox(
            w1,
            expected_int;
            rtol = 1e-12,
            atol = 1e-12 * maximum(abs, expected_int),
        )
        @test maximum(abs, w1 .- expected_raw) > 1.0
    end

    (w_other, _, hb_o, ha_o, _) = load_with("other3d", "3D_COMPRESSED", "IVEL")
    @test hb_o == ha_o
    @test isapprox(
        w_other,
        expected_raw;
        rtol = 1e-12,
        atol = 1e-12 * maximum(abs, expected_raw),
    )

    (w_2d, _, _, _, _) = load_with("cvm2", "2D_COMPRESSED", "IVEL")
    @test isapprox(
        w_2d,
        expected_raw;
        rtol = 1e-12,
        atol = 1e-12 * maximum(abs, expected_raw),
    )

    for bad_idep in ("IVEL", "IACC", "IVOLTS")
        @test_throws ErrorException load_with("cvm2", "3D_COMPRESSED", bad_idep)
    end
end
