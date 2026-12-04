# Test types.jl

@testset "Layer" begin
    n_au = RefractiveMaterial("main", "Au", "Rakic-LD")
    au = TransferMatrix.Layer(n_au, 10e-6)
    
    @test au.thickness ≈ 0.00001
    @test real(au.dispersion(2.0)) == 0.777149018404908
    @test imag(au.dispersion(2.0)) == 12.597128834355829
    
    n_sio2 = RefractiveMaterial("main", "SiO2", "Malitson")
    
    @test isa(au, TransferMatrix.Layer)
    @test_throws DomainError TransferMatrix.Layer(n_sio2, -1.0)

    λs = [1.0, 2.0, 3.0]
    dispersion = [1.5, 2.0, 2.5]
    extinction = [0.5, 1.0, 1.5]
    thickness = 1.0
    layer = TransferMatrix.Layer(λs, dispersion, extinction, thickness)
    
    @test isa(layer, TransferMatrix.Layer)
    @test layer.thickness == thickness
    @test layer.dispersion(1.0) == 1.5 + 0.5im
    @test layer.dispersion(2.0) == 2.0 + 1.0im
    @test layer.dispersion(3.0) == 2.5 + 1.5im

    zero_layer = TransferMatrix.Layer(λs, dispersion, extinction, 0.0)
    @test zero_layer.thickness == 0.0
end

@testset "Layer display" begin
    n = λ -> 1.5
    @test sprint(show, Layer(n, 0.1)) == "Layer(λ -> …, 0.1)"
    @test sprint(show, Layer(sqrt, 0.1)) == "Layer(sqrt, 0.1)"
    @test sprint(show, Layer(n, 0.3; mu=2)) == "Layer(λ -> …, 0.3; mu=…)"
    @test sprint(show, Layer(n, n, n, 0.5)) == "Layer(λ -> …, λ -> …, λ -> …, 0.5)"
    @test sprint(show, Layer(n, n, n, 0.5; euler=(0, 1, 0), mu=2)) ==
          "Layer(λ -> …, λ -> …, λ -> …, 0.5; euler=(0.0, 1.0, 0.0), mu=…)"
    # A raw 3-tuple from the inner constructor (no Euler angles) prints too
    @test sprint(show, Layer((n, n, n), nothing, 0.5)) == "Layer(λ -> …, λ -> …, λ -> …, 0.5)"
end

@testset "constant-index Layer" begin
    @test Layer(1.5, 0.1).dispersion(0.7) === 1.5
    @test Layer(2, 0.1).dispersion(0.7) === 2.0
    @test Layer(1.5 + 0.01im, 0.1).dispersion(0.7) === 1.5 + 0.01im
    @test sprint(show, Layer(1.5, 0.1)) == "Layer(1.5, 0.1)"
    @test sprint(show, Layer(1.5 + 0.01im, 0.1)) == "Layer(1.5 + 0.01im, 0.1)"
    aniso = Layer(1.6, 1.6, 1.8, 0.4; euler=(0, 0.5, 0))
    @test get_refractive_indices(aniso, 1.0) == (1.6, 1.6, 1.8)
    @test sprint(show, aniso) == "Layer(1.6, 1.6, 1.8, 0.4; euler=(0.0, 0.5, 0.0))"
    # Same results as the equivalent closures
    a = [Layer(1.0, 0.0), Layer(2.0 + 0.01im, 0.2), Layer(1.5, 0.0)]
    b = [Layer(λ -> 1.0, 0.0), Layer(λ -> 2.0 + 0.01im, 0.2), Layer(λ -> 1.5, 0.0)]
    ra, rb = transfer(0.6, a; θ=0.4), transfer(0.6, b; θ=0.4)
    @test ra.Rpp ≈ rb.Rpp && ra.Tss ≈ rb.Tss
    # A constant stack is concretely typed
    @test isconcretetype(eltype([Layer(1.0, 0.0), Layer(2.0, 0.2), Layer(1.5, 0.0)]))
end
