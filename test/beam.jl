# beam_transfer: focused beams and Gaussian thickness spread, checked against brute
# force sums of `transfer` written without package internals.

@testset "beam_transfer" begin
    _gl(n, a, b) = begin
        β = [k / sqrt(4k^2 - 1) for k in 1:n-1]; E = eigen(SymTridiagonal(zeros(n), β))
        ((b - a) / 2 .* E.values .+ (a + b) / 2, (b - a) / 2 .* 2 .* E.vectors[1, :] .^ 2)
    end
    air = λ -> 1.0 + 0im; caf2 = λ -> 1.42 + 0im
    au = drude(9.026, 0.02666)
    cav(L) = [Layer(air, 0.0), Layer(au, 0.019), Layer(air, L), Layer(au, 0.019), Layer(caf2, 0.0)]
    win(L) = [Layer(air, 0.0), Layer(caf2, 2000.0), Layer(au, 0.019), Layer(air, L),
              Layer(au, 0.019), Layer(caf2, 2000.0), Layer(air, 0.0)]
    λs = 1e4 ./ range(2200, 2300, length=41)

    @testset "types and validation" begin
        @test_throws ArgumentError FocusedBeam(0.0)
        @test_throws ArgumentError FocusedBeam(π / 2)
        @test_throws ArgumentError FocusedBeam(0.2; profile=:flat)
        @test_throws ArgumentError FocusedBeam(0.2; inner_angle=0.3)
        @test_throws ArgumentError GaussianSpread(-1.0)
        @test_throws ArgumentError beam_transfer(4.5, cav(8.92); spread=1 => GaussianSpread(0.01))
        @test_throws ArgumentError beam_transfer(4.5, cav(8.92); spread=3 => 0.01)
        @test_throws ArgumentError beam_transfer(4.5, win(8.92); spread=2 => GaussianSpread(0.01), incoherent=[2, 6])
        @test_throws ArgumentError beam_transfer(4.5, cav(8.92); θ=1.4, beam=FocusedBeam(0.3))
        @test_throws ArgumentError beam_transfer(4.5, cav(8.92); beam=FocusedBeam(0.1), quality=:fast)
        aniso = [Layer(air, 0.0), Layer(air, air, caf2, 1.0), Layer(caf2, 0.0)]
        @test_throws ArgumentError beam_transfer(4.5, aniso; beam=FocusedBeam(0.1))
    end

    @testset "plane wave and spread limits" begin
        for λ in λs
            r = transfer(λ, cav(8.92); θ=0.3)
            b = beam_transfer(λ, cav(8.92); θ=0.3)
            @test (b.Rp, b.Tp, b.Rs, b.Ts) == (r.Rpp, r.Tpp, r.Rss, r.Tss)
            @test b.evaluations == 1
            z = beam_transfer(λ, cav(8.92); θ=0.3, spread=3 => GaussianSpread(0.0))
            @test z.Tp == r.Tpp
            # σ → 0 through the analytic path reproduces the coherent stack
            t = beam_transfer(λ, cav(8.92); θ=0.3, spread=3 => GaussianSpread(1e-9))
            @test t.Tp ≈ r.Tpp atol=1e-12
            @test t.Rs ≈ r.Rss atol=1e-12
            # σ → ∞ is the incoherent layer
            w = beam_transfer(λ, cav(8.92); θ=0.3, spread=3 => GaussianSpread(5.0))
            ri = transfer(λ, cav(8.92); θ=0.3, incoherent=3)
            @test w.Ts ≈ ri.Tss atol=1e-12
            @test w.Rp ≈ ri.Rpp atol=1e-12
        end
    end

    @testset "spread against brute force" begin
        x, wx = _gl(801, -5, 5)
        wx = wx .* exp.(-x .^ 2 ./ 2); wx ./= sum(wx)
        σ = 0.044
        for (stack, g, inc) in ((cav, 3, nothing), (win, 4, [2, 6]))
            for λ in λs
                a = beam_transfer(λ, stack(8.92); θ=0.1, spread=g => GaussianSpread(σ), incoherent=inc)
                rs = [transfer(λ, stack(8.92 + σ * xi); θ=0.1, incoherent=inc) for xi in x]
                @test a.Tp ≈ sum(wx .* [r.Tpp for r in rs]) atol=1e-6
                @test a.Rs ≈ sum(wx .* [r.Rss for r in rs]) atol=1e-6
            end
        end
    end

    @testset "beam at normal incidence against brute force" begin
        for profile in (:uniform, :gaussian)
            beam = FocusedBeam(deg2rad(12); profile)
            ρ0 = sin(deg2rad(12)); ρm = profile === :uniform ? ρ0 : sin(deg2rad(24))
            ρ, wρ = _gl(2000, 0.0, ρm)
            wρ = wρ .* ρ .* (profile === :uniform ? 1.0 : exp.(-2 .* ρ .^ 2 ./ ρ0^2)); wρ ./= sum(wρ)
            for λ in λs[1:4:end]
                b = beam_transfer(λ, cav(8.92); beam)
                bf = sum(wρ[k] * (r = transfer(λ, cav(8.92); θ=asin(ρ[k])); (r.Tpp + r.Tss) / 2) for k in eachindex(ρ))
                @test b.Tp ≈ bf atol=3e-4
                @test b.Tp == b.Ts
                @test b.evaluations > 16
                d = beam_transfer(λ, cav(8.92); beam, quality=:draft)
                @test d.evaluations == 8
            end
        end
        # annular pupil: a cone with its centre blocked
        ann = FocusedBeam(deg2rad(20); inner_angle=deg2rad(10))
        film = [Layer(air, 0.0), Layer(λ -> 2.0 + 0im, 0.3), Layer(λ -> 1.5 + 0im, 0.0)]
        ρ, wρ = _gl(400, sin(deg2rad(10)), sin(deg2rad(20))); wρ = wρ .* ρ; wρ ./= sum(wρ)
        bf = sum(wρ[k] * (r = transfer(0.6, film; θ=asin(ρ[k])); (r.Rpp + r.Rss) / 2) for k in eachindex(ρ))
        @test beam_transfer(0.6, film; beam=ann).Rp ≈ bf atol=1e-5
    end

    @testset "tilted beam against a 2D pupil sum" begin
        film = [Layer(air, 0.0), Layer(λ -> 2.0 + 0im, 0.3), Layer(λ -> 1.5 + 0im, 0.0)]
        θc = deg2rad(55); α = deg2rad(10)
        ρ, wρ = _gl(120, 0.0, sin(α)); wρ = wρ .* ρ; wρ ./= sum(wρ)
        φs = range(0, 2π, length=241)[1:end-1]
        for λ in (0.5, 0.7)
            acc = zeros(4)
            for (k, r0) in enumerate(ρ), φ in φs
                # ray direction: pupil (ρ, φ) tilted by θc about y
                bx, by, bz = r0 * cos(φ), r0 * sin(φ), sqrt(1 - r0^2)
                d = [bx * cos(θc) + bz * sin(θc), by, -bx * sin(θc) + bz * cos(θc)]
                θr = acos(d[3])
                s = norm(d[1:2]) < 1e-12 ? [0.0, 1.0, 0.0] : [-d[2], d[1], 0.0] / norm(d[1:2])
                p = cross(s, d)
                share(e) = (er = e - dot(e, d) * d; (dot(er, p)^2, dot(er, s)^2) ./ (dot(er, p)^2 + dot(er, s)^2))
                pp, ps = share([cos(θc), 0.0, -sin(θc)]); sp, ss = share([0.0, 1.0, 0.0])
                r = transfer(λ, film; θ=θr)
                acc .+= wρ[k] / length(φs) .* [pp * r.Rpp + ps * r.Rss, pp * r.Tpp + ps * r.Tss,
                                               sp * r.Rpp + ss * r.Rss, sp * r.Tpp + ss * r.Tss]
            end
            b = beam_transfer(λ, film; θ=θc, beam=FocusedBeam(α))
            @test [b.Rp, b.Tp, b.Rs, b.Ts] ≈ acc atol=2e-5
            # the cone changes the result measurably near Brewster's angle
            @test abs(b.Rp - transfer(λ, film; θ=θc).Rpp) > 1e-3
            # draft: `azimuths` lines of 8 rays, close to accurate for a smooth film
            d = beam_transfer(λ, film; θ=θc, beam=FocusedBeam(α), quality=:draft)
            @test d.evaluations == 12 * 8
            @test [d.Rp, d.Tp, d.Rs, d.Ts] ≈ [b.Rp, b.Tp, b.Rs, b.Ts] atol=1e-3
            @test beam_transfer(λ, film; θ=θc, beam=FocusedBeam(α), quality=:draft, azimuths=5).evaluations == 5 * 8
        end
    end

    @testset "sharp oblique mode against a dense pupil sum" begin
        # a narrow DBR-cavity mode seen through a 10° cone at 30°: rays at different
        # azimuths reach the mode at different angles, so too few azimuths leave
        # ripple and error (the reason :accurate resolves the azimuth adaptively)
        lo(t) = Layer(λ -> 1.46 + 0im, t); hi(t) = Layer(λ -> 2.6 + 0im, t)
        q = 0.63 / 4
        dbr = vcat([Layer(air, 0.0)], repeat([lo(q / 1.46), hi(q / 2.6)], 4), [lo(0.2172)],
                   repeat([hi(q / 2.6), lo(q / 1.46)], 4), [Layer(λ -> 1.515 + 0im, 0.0)])
        θc = deg2rad(30); α = deg2rad(10)
        ρ, wρ = _gl(160, 0.0, sin(α)); wρ = wρ .* ρ; wρ ./= sum(wρ)
        φs = range(0, 2π, length=721)[1:end-1]
        function pupil_sum(λ)
            acc = zeros(4)
            for (k, r0) in enumerate(ρ), φ in φs
                bx, by, bz = r0 * cos(φ), r0 * sin(φ), sqrt(1 - r0^2)
                d = [bx * cos(θc) + bz * sin(θc), by, -bx * sin(θc) + bz * cos(θc)]
                s = [-d[2], d[1], 0.0] / norm(d[1:2]); p = cross(s, d)
                share(e) = (er = e - dot(e, d) * d; (dot(er, p)^2, dot(er, s)^2) ./ (dot(er, p)^2 + dot(er, s)^2))
                pp, ps = share([cos(θc), 0.0, -sin(θc)]); sp, ss = share([0.0, 1.0, 0.0])
                r = transfer(λ, dbr; θ=acos(d[3]))
                acc .+= wρ[k] / length(φs) .* [pp * r.Rpp + ps * r.Rss, pp * r.Tpp + ps * r.Tss,
                                               sp * r.Rpp + ss * r.Rss, sp * r.Tpp + ss * r.Tss]
            end
            return acc
        end
        grid = range(0.55, 0.65, length=401)
        λm = grid[argmin([transfer(λ, dbr; θ=θc).Rss for λ in grid])]
        for λ in (λm - 0.004, λm, λm + 0.002)
            b = beam_transfer(λ, dbr; θ=θc, beam=FocusedBeam(α))
            @test [b.Rp, b.Tp, b.Rs, b.Ts] ≈ pupil_sum(λ) atol=2e-4
        end
    end

    @testset "energy and units" begin
        film = [Layer(air, 0.0), Layer(λ -> 2.0 + 0im, 0.3), Layer(λ -> 1.5 + 0im, 0.0)]
        b = beam_transfer(0.6, film; θ=0.4, beam=FocusedBeam(0.2; profile=:gaussian))
        @test b.Rp + b.Tp ≈ 1 atol=1e-4
        @test b.Rs + b.Ts ≈ 1 atol=1e-4
        @test beam_transfer(600u"nm", film; beam=FocusedBeam(0.2)).Rp ≈ beam_transfer(0.6, film; beam=FocusedBeam(0.2)).Rp
    end
end
