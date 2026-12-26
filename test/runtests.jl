using Dates
using DSP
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

function write_test_cglib(
    path::AbstractString;
    dt::Real = 0.25,
    stf::Vector{Float32} = Float32[1, 0, 0, 0],
    tp::Real = 1.0,
    ts::Real = 2.0,
)
    nx, ny, nz = 2, 2, 2
    nt = length(stf)
    off_grid = 69
    off_comp = off_grid + 12 + 24 + 8 + nz * ny * nx * 8
    nleaf, nnode = 2, 2
    off_trace = off_comp + 14 + 4 + nleaf * 2 + 4 + nnode * 4 + nnode * 4
    nvals = nt * 6 * 3
    cbyte = cld(nvals, 8)
    cbits = nvals - (cbyte - 1) * 8
    cbits == 0 && (cbits = 8)
    trace_size = 4 + 4 + 4 + 4 + 4 + 1 + cbyte
    file_len = off_trace + nx * ny * nz * trace_size
    open(path, "w") do io
        write(io, zeros(UInt8, file_len))
        seek(io, 0)
        write(io, UInt8(0))
        seek(io, 1)
        write(io, UInt64[off_grid, off_comp, 0, 0])
        seek(io, 45)
        write(io, Int32(nt))
        write(io, Float32(dt))
        write(io, stf)
        seek(io, off_grid)
        write(io, Int32[nx, ny, nz])
        write(io, Float32[0, 0, 0, 1, 1, 1])
        seek(io, off_grid + 36)
        write(io, UInt64(off_grid + 44))
        grid = Array{UInt64,3}(undef, nz, ny, nx)
        for ix = 1:nx, iy = 1:ny, iz = 1:nz
            k = (ix - 1) + nx * ((iy - 1) + ny * (iz - 1))
            grid[iz, iy, ix] = UInt64(off_trace + k * trace_size)
        end
        seek(io, off_grid + 44)
        write(io, grid)
        seek(io, off_comp)
        write(io, Int8(4))
        write(io, Int8(8))
        write(io, Int32(0))
        write(io, 0.0)
        write(io, Int32(nleaf))
        leafv = zeros(UInt16, nleaf)
        leafv[1] = UInt16(0x0701)
        write(io, leafv)
        write(io, Int32(nnode))
        write(io, Int32[0, 1])
        write(io, Int32[0, 1])
        for ix = 1:nx, iy = 1:ny, iz = 1:nz
            k = (ix - 1) + nx * ((iy - 1) + ny * (iz - 1))
            seek(io, off_trace + k * trace_size)
            write(io, Float32(tp))
            write(io, Float32(ts))
            write(io, Int32(0))
            write(io, Float32(1.0))
            write(io, Int32(cbyte))
            write(io, Int8(cbits))
            write(io, zeros(UInt8, cbyte))
        end
    end
    return path
end

@testset "task 6.1 green header cache, concurrent reads and scangreenfile" begin
    mktempdir() do dir
        path = joinpath(dir, "tiny.bin")
        write_test_cglib(path; dt = 0.25, tp = 1.0, ts = 2.0)
        head = GMod._cached_cglib_readhead(path)
        @test head[1] == Int32(2) && head[2] == Int32(2) && head[3] == Int32(2)
        @test head[10] == Int32(4)
        @test isapprox(Float64(head[11]), 0.25; atol = 1e-7)
        @test head[12] == Float32[1, 0, 0, 0]
        @test GMod._cached_cglib_readhead(path) === head

        ref = GMod.cglib_readlocation(path, 0.5, 0.5, 0.5)
        stf, dt_r, tp_r, ts_r, w = ref
        @test stf == Float32[1, 0, 0, 0]
        @test isapprox(Float64(dt_r), 0.25; atol = 1e-7)
        @test isapprox(Float64(tp_r), 1.0; atol = 1e-5)
        @test isapprox(Float64(ts_r), 2.0; atol = 1e-5)
        @test size(w) == (4, 6, 3)
        expected = repeat(reshape(Float32[1, 2, 3, 4], 4, 1, 1), 1, 6, 3)
        @test isapprox(w, expected; atol = 1e-5)

        concurrent = Vector{Any}(undef, 16)
        Threads.@threads for k = 1:16
            concurrent[k] = GMod.cglib_readlocation(path, 0.5, 0.5, 0.5)
        end
        for r in concurrent
            @test r[1] == ref[1]
            @test r[2] == ref[2]
            @test r[3] == ref[3]
            @test r[4] == ref[4]
            @test r[5] == ref[5]
        end

        write_test_cglib(path; dt = 0.5, stf = Float32[2, 0, 0, 0])
        old_head = GMod._cached_cglib_readhead(path)
        @test isapprox(Float64(old_head[11]), 0.25; atol = 1e-7)
        GMod._clear_cglib_head_cache!(path)
        new_head = GMod._cached_cglib_readhead(path)
        @test isapprox(Float64(new_head[11]), 0.5; atol = 1e-7)
        replaced = GMod.cglib_readlocation(path, 0.5, 0.5, 0.5)
        @test isapprox(Float64(replaced[2]), 0.5; atol = 1e-7)
        @test replaced[1] == Float32[2, 0, 0, 0]

        gfpath = joinpath(dir, "scan.gf")
        model = [1.0 2.0 3.0 4.0 5.0 6.0; 7.0 8.0 9.0 10.0 11.0 12.0]
        meta = Dict{String,Any}(
            "modelname" => "cvm2",
            "network" => "SC",
            "station" => "STA",
            "component" => "Z",
            "depth" => 10.0,
            "dt" => 0.2,
            "type" => "3D_COMPRESSED",
            "model" => model,
        )
        data = [0.25 * sin(0.1 * i * j) + i / 100 for i = 1:13, j = 1:6]
        GMod.printgreenfile(gfpath, meta, data)
        (m, g) = GMod.scangreenfile(gfpath)
        @test size(g) == size(data)
        @test isapprox(g, data; rtol = 0, atol = 1e-14)
        @test m["modelname"] == "cvm2"
        @test m["network"] == "SC"
        @test m["station"] == "STA"
        @test m["component"] == "Z"
        @test m["type"] == "3D_COMPRESSED"
        @test m["depth"] == 10.0
        @test m["dt"] == 0.2
        @test m["model"] == model

        scans = Vector{Any}(undef, 8)
        Threads.@threads for k = 1:8
            scans[k] = GMod.scangreenfile(gfpath)
        end
        for (mk, gk) in scans
            @test gk == g
            @test mk["station"] == "STA"
        end

        rm(gfpath)
        meta2 = deepcopy(meta)
        meta2["station"] = "STA2"
        meta2["depth"] = 20.0
        data2 = reverse(data, dims = 1)
        GMod.printgreenfile(gfpath, meta2, data2)
        (m2, g2) = GMod.scangreenfile(gfpath)
        @test m2["station"] == "STA2"
        @test m2["depth"] == 20.0
        @test g2 == data2
    end
end

function ref_cglib_readtrace(
    io::IO,
    ix::Integer,
    iy::Integer,
    iz::Integer,
    nt::Integer,
    grid::Array{UInt64,3},
    nnode::Integer,
    leftnodes,
    rightnodes,
    leafv,
    bit_exp::Integer,
    expmask::Unsigned,
    expshift::Integer,
    bit_sig::Integer,
    sigmask::Unsigned,
)
    seek(io, grid[iz, iy, ix])
    tp = read(io, Float32)
    ts = read(io, Float32)
    nzero = read(io, Int32)
    decoded = zeros(Float32, nt, 6, 3)
    if nzero == nt
        return (tp, ts, decoded)
    end
    amp = read(io, Float32)
    cbyte = read(io, Int32)
    cbits = read(io, Int8)
    encoded = zeros(UInt8, cbyte)
    read!(io, encoded)

    nt_active = nt - nzero
    idata = 1
    ibyte = 0
    ibit = 8
    inode = nnode
    while true
        ibit += 1
        if ibit == 9
            ibit = 1
            ibyte += 1
        end
        inode = iszero(encoded[ibyte] & GMod.cglib_bitorflag[ibit]) ?
                leftnodes[inode] : rightnodes[inode]
        if iszero(leftnodes[inode])
            it = mod(idata - 1, nt_active) + 1
            im = mod(fld(idata - 1, nt_active), 6) + 1
            ic = fld(idata - 1, nt_active * 6) + 1
            it += nzero
            pretype = (leafv[inode] >> (bit_exp + bit_sig)) & 0b11
            if it == 1
                hp = 0.0
            elseif it == 2
                hp = GMod.cglib_predict(0.0, 0.0, decoded[it-1, im, ic], pretype)
            elseif it == 3
                hp = GMod.cglib_predict(
                    0.0,
                    decoded[it-2, im, ic],
                    decoded[it-1, im, ic],
                    pretype,
                )
            else
                hp = GMod.cglib_predict(
                    decoded[it-3, im, ic],
                    decoded[it-2, im, ic],
                    decoded[it-1, im, ic],
                    pretype,
                )
            end
            decoded[it, im, ic] =
                hp + GMod.cglib_decodenum(
                    leafv[inode],
                    expmask,
                    bit_sig,
                    sigmask,
                    expshift,
                ) * Float64(amp)
            idata += 1
            inode = nnode
        end
        if ibyte == cbyte && ibit == cbits
            break
        end
    end
    return (tp, ts, decoded)
end

function write_rich_test_cglib(path::AbstractString; dt::Real = 0.25, stf = Float32[1, 1, 0, 0, 0])
    nx, ny, nz = 2, 2, 2
    nt = length(stf)
    bit_exp, bit_sig = Int8(4), Int8(8)
    leafv = UInt16[0x0701, 0x17ff, 0x2601]
    leftnodes = Int32[0, 0, 0, 1, 4]
    rightnodes = Int32[0, 0, 0, 3, 2]
    nleaf, nnode = length(leafv), 5
    codes = Dict{Int,Vector{Int}}(1 => [0, 0], 2 => [1], 3 => [0, 1])

    off_grid = 53 + 4 * nt
    off_comp = off_grid + 44 + 8 * nx * ny * nz
    off_trace =
        off_comp + 14 + 4 + 2 * nleaf + 4 + 4 * nnode + 4 * nnode

    open(path, "w") do io
        write(io, zeros(UInt8, off_trace))
        seek(io, 0)
        write(io, UInt8(0))
        seek(io, 1)
        write(io, UInt64[off_grid, off_comp, 0, 0])
        seek(io, 45)
        write(io, Int32(nt))
        write(io, Float32(dt))
        write(io, stf)
        seek(io, off_grid)
        write(io, Int32[nx, ny, nz])
        write(io, Float32[0, 0, 0, 1, 1, 1])
        write(io, UInt64(off_grid + 44))

        seek(io, off_comp)
        write(io, bit_exp)
        write(io, bit_sig)
        write(io, Int32(0))
        write(io, 0.0)
        write(io, Int32(nleaf))
        write(io, leafv)
        write(io, Int32(nnode))
        write(io, leftnodes)
        write(io, rightnodes)

        grid = Array{UInt64,3}(undef, nz, ny, nx)
        nz_list = (0, 1, 2, 3, nt, 1, 0, 4)
        k = 0
        for ix = 1:nx, iy = 1:ny, iz = 1:nz
            k += 1
            grid[iz, iy, ix] = UInt64(position(io))
            tp_k = Float32(1.0 + 0.5 * k)
            ts_k = Float32(2.0 + 0.25 * k)
            nzero_k = nz_list[k]
            write(io, tp_k)
            write(io, ts_k)
            write(io, Int32(nzero_k))
            if nzero_k == nt
                continue
            end
            amp_k = Float32(0.5 + 0.25 * k)
            nvals = (nt - nzero_k) * 18
            bits = Int[]
            state = UInt64(1009 + 97k)
            for _ = 1:nvals
                state = (state * UInt64(0x9e3779b97f4a7c15) + UInt64(0xbf58476d1ce4e5b9)) % (UInt64(1) << 32)
                leaf_id = Int(state % 3) + 1
                append!(bits, codes[leaf_id])
            end
            nbits = length(bits)
            cbyte = cld(nbits, 8)
            cbits = mod(nbits - 1, 8) + 1
            encoded = zeros(UInt8, cbyte)
            for (m, b) in enumerate(bits)
                b == 1 || continue
                byte_i = fld(m - 1, 8) + 1
                bit_i = mod(m - 1, 8) + 1
                encoded[byte_i] |= (UInt8(0x80) >> (bit_i - 1))
            end
            write(io, amp_k)
            write(io, Int32(cbyte))
            write(io, Int8(cbits))
            write(io, encoded)
        end
        seek(io, off_grid + 44)
        write(io, grid)
    end
    return (nleaf = nleaf, nnode = nnode, off_comp = off_comp, nleaf_v = length(leafv))
end

@testset "task 6.1 rich cglib old-reference decode and bounds guards" begin
    mktempdir() do dir
        path = joinpath(dir, "rich.bin")
        info = write_rich_test_cglib(path)
        head = GMod._cached_cglib_readhead(path)
        parp = (
            head[10], head[13], head[22], head[23], head[24], head[21],
            head[14], head[15], head[16], head[17], head[18],
        )
        open(path) do io
            for iz = 1:2, iy = 1:2, ix = 1:2
                got = GMod.cglib_readtrace(io, ix, iy, iz, parp...)
                ref = ref_cglib_readtrace(io, ix, iy, iz, parp...)
                @test got[1] == ref[1]
                @test got[2] == ref[2]
                @test got[3] == ref[3]
            end
        end

        # Non-degenerate channels and non-zero leading samples are actually exercised.
        open(path) do io
            g11 = GMod.cglib_readtrace(io, 1, 1, 1, parp...)
            @test length(unique(g11[3][:, 1, 1])) > 2
            @test any(g11[3][:, 1, 1] .!= g11[3][:, 2, 1])
            g22 = GMod.cglib_readtrace(io, 2, 1, 1, parp...) # nzero == nt case
            @test all(iszero, g22[3])
        end

        # Trilinear interpolation against old-reference corner traces.
        x, y, z = 0.37, 0.62, 0.41
        serial = GMod.cglib_readlocation(path, x, y, z)
        ref_w = zeros(Float32, head[10], 6, 3)
        ref_tp, ref_ts = 0.0, 0.0
        open(path) do io
            for (dx, wx) in ((0, 1 - (x - 0.0)), (1, x - 0.0)),
                (dy, wy) in ((0, 1 - (y - 0.0)), (1, y - 0.0)),
                (dz, wz) in ((0, 1 - (z - 0.0)), (1, z - 0.0))
                rt = ref_cglib_readtrace(io, 1 + dx, 1 + dy, 1 + dz, parp...)
                wgt = wx * wy * wz
                ref_w .+= rt[3] .* wgt
                ref_tp += rt[1] * wgt
                ref_ts += rt[2] * wgt
            end
        end
        @test isapprox(serial[5], ref_w; rtol = 1e-5, atol = 1e-6)
        @test isapprox(serial[3], ref_tp; rtol = 1e-5, atol = 1e-5)
        @test isapprox(serial[4], ref_ts; rtol = 1e-5, atol = 1e-5)

        conc = Vector{Any}(undef, 16)
        Threads.@threads for i = 1:16
            conc[i] = GMod.cglib_readlocation(path, x, y, z)
        end
        @test all(r -> r == serial, conc)

        # Neither normal nor failing loads may leak open file descriptors.
        function open_fds_for(target)
            c = 0
            for fd in readdir("/proc/self/fd")
                try
                    readlink(joinpath("/proc/self/fd", fd)) == abspath(target) && (c += 1)
                catch
                end
            end
            return c
        end
        for _ = 1:20
            @test_throws ErrorException GMod.cglib_readlocation(path, 999.0, 0.5, 0.5)
        end
        @test open_fds_for(path) == 0

        # Corrupted Huffman child index must throw BoundsError rather than read out of bounds.
        badpath = joinpath(dir, "corrupt.bin")
        cp(path, badpath)
        left_off = info.off_comp + 14 + 4 + 2 * info.nleaf + 4
        open(badpath, "r+") do io
            # Root index is nnode (=5); set its left child to an out-of-range index.
            seek(io, left_off + 4 * (info.nnode - 1))
            write(io, Int32(99))
            seek(io, (53 + 4 * head[10]) + 44)
            first_grid_off = read(io, UInt64)
            enc_off = Int(first_grid_off) + 4 + 4 + 4 + 4 + 4 + 1
            seek(io, enc_off)
            b0 = read(io, UInt8)
            seek(io, enc_off)
            write(io, b0 & UInt8(0x7f))
        end
        GMod._clear_cglib_head_cache!(badpath)
        bad_head = GMod._cached_cglib_readhead(badpath)
        bad_parp = (
            bad_head[10], bad_head[13], bad_head[22], bad_head[23], bad_head[24],
            bad_head[21], bad_head[14], bad_head[15], bad_head[16], bad_head[17], bad_head[18],
        )
        @test_throws BoundsError open(
            io -> GMod.cglib_readtrace(io, 1, 1, 1, bad_parp...),
            badpath,
        )
    end
end

function rewrite_gf_header(
    path::AbstractString;
    drop_tp::Bool = false,
    drop_ts::Bool = false,
    tp_value = nothing,
    ts_value = nothing,
)
    lines = readlines(path)
    out = String[]
    for line in lines
        if startswith(line, "# tp ")
            drop_tp && continue
            tp_value !== nothing && (line = "# tp Float64 $(tp_value)")
        elseif startswith(line, "# ts ")
            drop_ts && continue
            ts_value !== nothing && (line = "# ts Float64 $(ts_value)")
        end
        push!(out, line)
    end
    write(path, join(out, "\n") * "\n")
    return path
end

@testset "task 6.2 STF kernel cache, load! copy/resample and tt contract" begin
    ot = DateTime(2026, 11, 22, 6, 30, 5)
    dt = 0.2
    npts = 2000
    tg = [
        sin(0.017 * i * j + 0.3 * j) * exp(-((i - 300) / 120.0)^2) + 0.002 * j for
        i = 1:npts, j = 1:6
    ]
    (gref, area_ref) = ref_deconv_waveforms(tg, dt, 1.0, 1.0)
    (g1, area1) = GMod._deconv_green!(copy(tg), dt, 1.0, 1.0)
    @test isapprox(area1, area_ref; rtol = 1e-12)
    @test isapprox(g1, gref; rtol = 1e-10, atol = 1e-10 * maximum(abs, gref))
    (gref2, area_ref2) = ref_deconv_waveforms(tg, dt, 1.0, 1.5)
    (g2, area2) = GMod._deconv_green!(copy(tg), dt, 1.0, 1.5)
    @test isapprox(area2, area_ref2; rtol = 1e-12)
    @test isapprox(g2, gref2; rtol = 1e-10, atol = 1e-10 * maximum(abs, gref2))
    @test isapprox(area1, area2; rtol = 1e-12)
    @test maximum(abs, g1 .- g2) > 1e-6

    outs = Vector{Any}(undef, 8)
    Threads.@threads for k = 1:8
        if isodd(k)
            outs[k] = GMod._deconv_green!(copy(tg), dt, 1.0, 1.0)
        else
            outs[k] = GMod._deconv_green!(copy(tg), dt, 1.0, 1.5)
        end
    end
    for k = 1:8
        gk, areak = outs[k]
        if isodd(k)
            @test isapprox(gk, g1; rtol = 1e-12, atol = 1e-12 * maximum(abs, g1))
            @test areak == area1
        else
            @test isapprox(gk, g2; rtol = 1e-12, atol = 1e-12 * maximum(abs, g2))
            @test areak == area2
        end
    end

    function load_case(; target_dt = dt, drop_tp = false, drop_ts = false, tp_value = nothing, ts_value = nothing, offset_s = -10.0, trim_end_s = 180.0)
        mktempdir() do dir
            (env, s) = make_green_env(dir, ot; depth = 12.0, trim_s = (0.0, trim_end_s))
            s["green_model"] = "cvm2"
            s["green_modeltype"] = "3D_COMPRESSED"
            s["meta_idep"] = "IDISP"
            s["green_dt"] = target_dt
            s["base_begintime"] = ot + Second(offset_s)
            s["phases"] = Setting[
                Setting("type" => "P", "tt" => 123.0),
                Setting("type" => "S", "tt" => 456.0),
            ]
            gfp = write_synthetic_gf!(s, env, tg, dt; modeltype = "3D_COMPRESSED")
            rewrite_gf_header(
                gfp;
                drop_tp = drop_tp,
                drop_ts = drop_ts,
                tp_value = tp_value,
                ts_value = ts_value,
            )
            GMod.load!(s, env)
            return (s = deepcopy(s), env = deepcopy(env))
        end
    end

    direct = load_case()
    gsrc, _ = GMod._deconv_green!(copy(tg), dt, 1.0, 1.0)
    GMod._integrate_to_displacement!(gsrc, dt)
    expected_direct = zeros(900, 6)
    for j = 1:6
        DP.resample!(view(expected_direct, :, j), gsrc[1:900, j])
    end
    @test isapprox(
        direct.s["green_fun"],
        expected_direct;
        rtol = 1e-12,
        atol = 1e-12 * maximum(abs, expected_direct),
    )
    @test isapprox(direct.s["phases"][1]["tt"], 20.0; rtol = 1e-12)
    @test isapprox(direct.s["phases"][2]["tt"], 30.0; rtol = 1e-12)

    # Odd equal-sampled window must also match stage-5 spectral truncation.
    odd_direct = load_case(trim_end_s = 901 * dt)
    @test size(odd_direct.s["green_fun"], 1) == 901
    expected_odd = zeros(size(odd_direct.s["green_fun"]))
    for j = 1:6
        DP.resample!(view(expected_odd, :, j), gsrc[1:901, j])
    end
    @test isapprox(
        odd_direct.s["green_fun"],
        expected_odd;
        rtol = 1e-10,
        atol = 1e-10 * maximum(abs, expected_odd),
    )

    # Direct odd-length helper check against explicit FFT mode removal (m = div(n, 2)).
    n_odd = 101
    m_odd = div(n_odd, 2)
    g_odd = [sin(0.13 * i + 0.7 * j) + 0.03 * i * j for i = 1:n_odd, j = 1:6]
    wr_odd = zeros(n_odd, 6)
    GMod._copy_equal_sampled_green!(wr_odd, g_odd, 0, n_odd)
    F_odd = GMod.FFTW.fft(g_odd, 1)
    F_odd[m_odd + 1, :] .= 0
    F_odd[n_odd - m_odd + 1, :] .= 0
    ref_fft_odd = real.(GMod.FFTW.ifft(F_odd, 1))
    @test isapprox(wr_odd, ref_fft_odd; rtol = 1e-12, atol = 1e-12)

    resampled = load_case(target_dt = 2 * dt)
    expected_re = zeros(900, 6)
    for j = 1:6
        DP.resample!(view(expected_re, 1:450, j), gsrc[1:900, j])
    end
    @test size(resampled.s["green_fun"]) == (900, 6)
    @test isapprox(
        resampled.s["green_fun"],
        expected_re;
        rtol = 1e-12,
        atol = 1e-12 * maximum(abs, expected_re),
    )

    no_tp = load_case(drop_tp = true)
    @test isnan(no_tp.s["phases"][1]["tt"])
    @test isapprox(no_tp.s["phases"][2]["tt"], 30.0; rtol = 1e-12)
    no_ts = load_case(drop_ts = true)
    @test isapprox(no_ts.s["phases"][1]["tt"], 20.0; rtol = 1e-12)
    @test isnan(no_ts.s["phases"][2]["tt"])
    nan_tp = load_case(tp_value = "NaN")
    @test isnan(nan_tp.s["phases"][1]["tt"])
    @test isapprox(nan_tp.s["phases"][2]["tt"], 30.0; rtol = 1e-12)
    inf_ts = load_case(ts_value = "Inf")
    @test isapprox(inf_ts.s["phases"][1]["tt"], 20.0; rtol = 1e-12)
    @test isnan(inf_ts.s["phases"][2]["tt"])

    mktempdir() do dir
        (env, s) = make_green_env(dir, ot; depth = 10.0, trim_s = (0.0, 180.0))
        s["green_model"] = "cvm2"
        s["green_modeltype"] = "3D_COMPRESSED"
        s["meta_idep"] = "IDISP"
        s["green_dt"] = dt
        s["base_begintime"] = ot - Second(10)
        s["phases"] = Setting[Setting("type" => "P", "tt" => 123.0)]
        gfp = write_synthetic_gf!(s, env, tg, dt; modeltype = "3D_COMPRESSED")
        GMod.load!(s, env)
        @test isfinite(s["phases"][1]["tt"])
        env["algorithm"]["searchdepth"] = 12.0
        gfp2 = write_synthetic_gf!(s, env, tg, dt; modeltype = "3D_COMPRESSED")
        rewrite_gf_header(gfp2; drop_tp = true)
        GMod.load!(s, env)
        @test isnan(s["phases"][1]["tt"])

        copies = [deepcopy(s) for _ = 1:6]
        Threads.@threads for k = 1:6
            GMod.load!(copies[k], env)
        end
        refs = deepcopy(s)
        GMod.load!(refs, env)
        for c in copies
            @test isapprox(c["green_fun"], refs["green_fun"]; rtol = 1e-12, atol = 1e-12)
            @test c["green_stf_area"] == refs["green_stf_area"]
        end
    end
end

function xcorr_fixture()
    ot = DateTime(2026, 11, 22, 6, 30, 5)
    base = Float64[
        0.5 * sin(0.07 * i) + 0.2 * cos(0.19 * i) + 0.05 * sin(0.31 * i) + 0.001 * i for
        i = 1:600
    ]
    green = Float64[
        sin(0.03 * k * j + 0.2 * j) * exp(-((k - 120) / 80.0)^2) for
        k = 1:400, j = 1:6
    ]
    station = Setting(
        "network" => "SC",
        "station" => "STA",
        "component" => "Z",
        "meta_dt" => 0.1,
        "green_dt" => 0.2,
        "base_begintime" => ot,
        "base_record" => base,
        "green_fun" => green,
    )
    phase = Setting(
        "type" => "P",
        "at" => ot + Second(20),
        "tt" => 10.0,
        "xcorr_dt" => 0.2,
        "xcorr_order" => 4,
        "xcorr_band" => [0.05, 0.2],
        "xcorr_maxlag" => 3.0,
        "xcorr_trim" => [-5.0, 15.0],
        "xcorr_weight" => 1.0,
        "polarity_obs" => 1.0,
        "polarity_trim" => [0.0, 2.0],
        "polarity_weight" => 0.3,
    )
    env = Setting(
        "algorithm" => Setting("misfit" => ["XCorr", "Polarity"], "weight" => [1.0, 0.3]),
    )
    return (ot = ot, station = station, phase = phase, env = env)
end

function ref_xcorr_preprocess(phase::Setting, station::Setting)
    w = deepcopy(station["base_record"])
    w_resample = DP.resample(w, station["meta_dt"] / phase["xcorr_dt"])
    fltr = DSP.digitalfilter(
        DSP.Bandpass(phase["xcorr_band"][1], phase["xcorr_band"][2]),
        DSP.Butterworth(phase["xcorr_order"]);
        fs = 1 / phase["xcorr_dt"],
    )
    w_filt = DSP.filtfilt(fltr, w_resample)
    (_, w_trim, _) = DP.cut(
        w_filt,
        station["base_begintime"],
        phase["at"] + JSM.XCorr._Second(phase["xcorr_trim"][1]),
        phase["at"] + JSM.XCorr._Second(phase["xcorr_trim"][2]),
        JSM.XCorr._Second(phase["xcorr_dt"]),
    )
    nm = norm(w_trim)
    w_trim ./= nm
    g = deepcopy(station["green_fun"])
    g_resample = DP.resample(g, station["green_dt"] / phase["xcorr_dt"])
    g_filt = DSP.filtfilt(fltr, g_resample)
    g_trim = zeros(length(w_trim), 6)
    _gshift =
        JSM.XCorr._Second(phase["tt"] + phase["xcorr_trim"][1]) /
        JSM.XCorr._Second(phase["xcorr_dt"]) |> _t -> round(Int, _t)
    DP.cut!(g_trim, g_filt, _gshift, 1, length(w_trim))
    txcorr = permutedims(
        JSM.XCorr._xcorr(
            w_trim,
            g_trim;
            maxlag = round(Int, phase["xcorr_maxlag"] / phase["xcorr_dt"]),
        ),
    )
    amp = zeros(6, 6)
    for i = 1:6, j = 1:6, k in axes(g_trim, 1)
        amp[i, j] += g_trim[k, i] * g_trim[k, j]
    end
    return (w_trim = w_trim, g_trim = g_trim, txcorr = txcorr, amp = amp)
end

@testset "task 6.4 XCorr/Polarity validation, cache invalidation and misfit guards" begin
    fx = xcorr_fixture()
    phase, station, env = fx.phase, fx.station, fx.env
    u = collect(0.1:(0.1):2.5)
    v = [sin(0.2 * j * k + 0.1 * j) for k = 1:8, j = 1:3]
    @test isapprox(
        JSM.XCorr._xcorr_transposed(u, v, 4),
        permutedims(JSM.XCorr._xcorr(u, v; maxlag = 4));
        rtol = 1e-13,
        atol = 1e-13,
    )
    big_lag_ref = permutedims(JSM.XCorr._xcorr(u, v; maxlag = 80))
    big_lag_got = JSM.XCorr._xcorr_transposed(u, v, 80)
    @test size(big_lag_got) == size(big_lag_ref) == (size(v, 2), 2 * length(u) + 2 * size(v, 1) - 1)
    @test isapprox(big_lag_got, big_lag_ref; rtol = 1e-12, atol = 1e-12)

    p = deepcopy(phase)
    s = deepcopy(station)
    JSM.XCorr.preprocess!(p, s, env)
    ref = ref_xcorr_preprocess(phase, station)
    @test isapprox(p["xcorr_record"], ref.w_trim; rtol = 1e-11, atol = 1e-11)
    @test isapprox(p["xcorr_greenfun"], ref.g_trim; rtol = 1e-11, atol = 1e-11)
    @test isapprox(p["xcorr_relation"], ref.txcorr; rtol = 1e-10, atol = 1e-10)
    @test isapprox(p["xcorr_synamp"], ref.amp; rtol = 1e-11, atol = 1e-11)

    function ref_xcorr_detail(phase, m, txcorr)
        amp = sqrt(max(0.0, dot(m, phase["xcorr_synamp"], m)))
        maxv = 0.0
        iv = 0
        for j in axes(txcorr, 2)
            tv = sum(txcorr[i, j] * m[i] for i = 1:6)
            if tv > maxv
                maxv = tv
                iv = j
            end
        end
        n = round(Int, (size(txcorr, 2) + 1) / 2)
        return (iv - n) * phase["xcorr_dt"]
    end
    for m in ([1.0, 0, 0, 0, 0, 0], [0.6, -0.2, 0.4, 0.5, -0.1, 0.3], [-0.3, 0.8, 0.1, -0.2, 0.4, 0.5])
        @test isapprox(
            JSM.XCorr.detail(p, m),
            ref_xcorr_detail(p, m, ref.txcorr);
            rtol = 1e-12,
            atol = 1e-12,
        )
    end
    for (col_peak, expected_shift) in ((3, -0.6), (6, 0.0), (9, 0.6))
        rel_shift = zeros(6, 11)
        rel_shift[1, col_peak] = 2.0
        ps = Setting(
            "xcorr_synamp" => Matrix{Float64}(I, 6, 6),
            "xcorr_relation" => rel_shift,
            "xcorr_dt" => 0.2,
        )
        @test JSM.XCorr.misfit(ps, [1.0, 0, 0, 0, 0, 0]) == 0.0
        @test isapprox(JSM.XCorr.detail(ps, [1.0, 0, 0, 0, 0, 0]), expected_shift; atol = 1e-15)
    end

    key1 = p["_xcorr_obs_key"]
    rec1 = p["xcorr_record"]
    rel1 = copy(p["xcorr_relation"])
    syn1 = copy(p["xcorr_synamp"])
    JSM.XCorr.preprocess!(p, s, env)
    @test p["_xcorr_obs_key"] == key1
    @test p["xcorr_record"] === rec1
    @test p["xcorr_relation"] == rel1
    @test p["xcorr_synamp"] == syn1

    s["base_record"][1] += 0.25
    JSM.XCorr.preprocess!(p, s, env)
    @test p["_xcorr_obs_key"] != key1
    @test p["xcorr_record"] !== rec1
    ref_mut = ref_xcorr_preprocess(phase, s)
    @test isapprox(p["xcorr_record"], ref_mut.w_trim; rtol = 1e-11, atol = 1e-11)
    @test isapprox(p["xcorr_relation"], ref_mut.txcorr; rtol = 1e-10, atol = 1e-10)

    p2 = deepcopy(phase)
    s2 = deepcopy(station)
    JSM.XCorr.preprocess!(p2, s2, env)
    key_replace = p2["_xcorr_obs_key"]
    rec_replace = p2["xcorr_record"]
    s2["base_record"] = copy(s2["base_record"])
    JSM.XCorr.preprocess!(p2, s2, env)
    @test p2["_xcorr_obs_key"] != key_replace
    @test p2["xcorr_record"] !== rec_replace
    ref_replace = ref_xcorr_preprocess(phase, s2)
    @test isapprox(p2["xcorr_record"], ref_replace.w_trim; rtol = 1e-11, atol = 1e-11)

    mutations = [
        ("meta_dt", (sk, pk) -> (sk["meta_dt"] = 0.05)),
        ("base_begintime", (sk, pk) -> (sk["base_begintime"] += Second(1))),
        ("at", (sk, pk) -> (pk["at"] += Second(2))),
        ("band", (sk, pk) -> (pk["xcorr_band"] = [0.04, 0.18])),
        ("order", (sk, pk) -> (pk["xcorr_order"] = 2)),
        ("xdt", (sk, pk) -> (pk["xcorr_dt"] = 0.25)),
        ("trim", (sk, pk) -> (pk["xcorr_trim"] = [-4.0, 12.0])),
    ]
    for (name, mutate!) in mutations
        pk = deepcopy(phase)
        sk = deepcopy(station)
        JSM.XCorr.preprocess!(pk, sk, env)
        key0 = pk["_xcorr_obs_key"]
        mutate!(sk, pk)
        JSM.XCorr.preprocess!(pk, sk, env)
        @test pk["_xcorr_obs_key"] != key0
        refk = ref_xcorr_preprocess(pk, sk)
        @test isapprox(pk["xcorr_record"], refk.w_trim; rtol = 1e-10, atol = 1e-10)
        @test isapprox(pk["xcorr_relation"], refk.txcorr; rtol = 1e-9, atol = 1e-9)
        @test isapprox(pk["xcorr_synamp"], refk.amp; rtol = 1e-10, atol = 1e-10)
    end

    for mode in (:delete_key, :missing_val, :nan, :inf, :neg_inf)
        pk = deepcopy(phase)
        sk = deepcopy(station)
        if mode === :delete_key
            delete!(pk, "tt")
        elseif mode === :missing_val
            pk["tt"] = missing
        elseif mode === :nan
            pk["tt"] = NaN
        elseif mode === :inf
            pk["tt"] = Inf
        else
            pk["tt"] = -Inf
        end
        @test_throws ArgumentError JSM.XCorr.preprocess!(pk, sk, env)
        @test_throws ArgumentError JSM.Polarity.preprocess!(pk, sk, env)
    end

    p_nonp = deepcopy(phase)
    p_nonp["type"] = "S"
    delete!(p_nonp, "tt")
    @test JSM.Polarity.preprocess!(p_nonp, deepcopy(station), env) === nothing

    pol = deepcopy(phase)
    st_pol = deepcopy(station)
    before_green = copy(st_pol["green_fun"])
    JSM.Polarity.preprocess!(pol, st_pol, env)
    @test st_pol["green_fun"] == before_green
    @test length(pol["polarity_syn"]) == 6
    expected_pol = DP.cut(
        st_pol["green_fun"],
        st_pol["base_begintime"],
        st_pol["base_begintime"] + Millisecond(round(Int, (pol["tt"] + pol["polarity_trim"][1]) * 1e3)),
        st_pol["base_begintime"] + Millisecond(round(Int, (pol["tt"] + pol["polarity_trim"][2]) * 1e3)),
        Millisecond(round(Int, st_pol["green_dt"] * 1e3)),
    )[2]
    @test pol["polarity_greenfun"] == expected_pol
    for j = 1:6
        @test isapprox(
            pol["polarity_syn"][j],
            sum(expected_pol[:, j]);
            rtol = 1e-12,
            atol = 1e-12,
        )
    end

    pz = Setting(
        "xcorr_synamp" => zeros(6, 6),
        "xcorr_relation" => zeros(6, 3),
        "xcorr_dt" => 0.2,
    )
    @test isnan(JSM.XCorr.misfit(pz, [1.0, 0, 0, 0, 0, 0]))
    pguard = Setting(
        "xcorr_synamp" => Matrix{Float64}(I, 6, 6),
        "xcorr_relation" => reshape([1.0000001, 0, 0, 0, 0, 0], 6, 1),
        "xcorr_dt" => 0.2,
    )
    @test JSM.XCorr.misfit(pguard, [1.0, 0, 0, 0, 0, 0]) == 0.0
    @test isnan(
        JSM.Polarity.misfit(
            Setting("polarity_obs" => NaN, "polarity_syn" => Tuple(zeros(6))),
            [1.0, 0, 0, 0, 0, 0],
        ),
    )
    @test JSM.Polarity.misfit(
        Setting("polarity_obs" => 0.0, "polarity_syn" => (1.0, 0.0, 0.0, 0.0, 0.0, 0.0)),
        zeros(6),
    ) == 0.0
    @test JSM.Polarity.misfit(
        Setting("polarity_obs" => 1.0, "polarity_syn" => (0.0, 0.0, 0.0, 0.0, 0.0, 0.0)),
        [1.0, 0, 0, 0, 0, 0],
    ) == 1.0

    p_zw = deepcopy(phase)
    p_zw["xcorr_weight"] = 0.0
    p_zw["polarity_weight"] = 0.0
    @test JSM.XCorr.weight(p_zw, station, env) == 0.0
    @test JSM.Polarity.weight(p_zw, station, env) == 0.0

    outs = Vector{Any}(undef, 8)
    Threads.@threads for k = 1:8
        pk = deepcopy(phase)
        sk = deepcopy(station)
        if k % 2 == 0
            pk["xcorr_band"] = [0.04, 0.18]
            pk["xcorr_order"] = 2
        end
        JSM.XCorr.preprocess!(pk, sk, env)
        JSM.Polarity.preprocess!(pk, sk, env)
        outs[k] = (
            copy(pk["xcorr_relation"]),
            copy(pk["xcorr_synamp"]),
            copy(pk["xcorr_record"]),
            pk["polarity_syn"],
        )
    end
    for k = 1:8
        pk = deepcopy(phase)
        sk = deepcopy(station)
        if k % 2 == 0
            pk["xcorr_band"] = [0.04, 0.18]
            pk["xcorr_order"] = 2
        end
        refk = ref_xcorr_preprocess(pk, sk)
        @test isapprox(outs[k][1], refk.txcorr; rtol = 1e-10, atol = 1e-10)
        @test isapprox(outs[k][2], refk.amp; rtol = 1e-10, atol = 1e-10)
        @test isapprox(outs[k][3], refk.w_trim; rtol = 1e-10, atol = 1e-10)
    end
end
