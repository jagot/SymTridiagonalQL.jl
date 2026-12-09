# Regression tests for breakdowns of the complex-symmetric QL
# iteration, where the rotation parameters cannot be formed.

import SymTridiagonalQL: cancellation_imminent, eigvals_3x3, cubic_shift

@testset "Breakdowns" begin
    @testset "cancellation_imminent" begin
        # 1 + w² = 0 exactly for w = ±i
        @test cancellation_imminent(ComplexF64(0, 1))
        @test cancellation_imminent(ComplexF64(0, -1))
        @test !cancellation_imminent(0.3 + 0.0im)
        @test !cancellation_imminent(ComplexF64(0.5, 0.5))
        @test !cancellation_imminent(1.0)
    end

    @testset "Isotropic rotation vectors: nilpotent 3×3" begin
        # D = 0, E = (1, i): (G, F) is isotropic (G² + F² = 0) in the
        # first rotation, whatever the (zero) shift is. The matrix is
        # nilpotent, T³ = 0, so all eigenvalues are zero; since it is
        # defective they can only be resolved to ∼ ϵ^(1/3).
        H = SymTridiagonal(zeros(ComplexF64, 3), ComplexF64[1, im])
        for shift_mode in 0:3
            ee = triql_vectors(H; shift_mode=shift_mode)
            # A Jordan block of size 3 is resolved to ∼ ϵ^(1/3) at best,
            # and the deflation tolerance is √ϵ.
            @test all(λ -> abs(λ) < 1e-2, ee.values)
            # The eigenvectors of a defective matrix are (nearly)
            # parallel, and their norms blow up, even though the
            # transformation is complex orthogonal: Q'Q = I holds to
            # ϵ‖Q‖², and the residual is backward stable, relative to
            # ‖Q‖.
            Q = ee.vectors
            @test norm(Matrix(H)*Q - Q*Diagonal(ee.values)) < 1e-5*norm(Q)
            @test norm(transpose(Q)*Q - I) < 1e-7*norm(Q)^2
        end
    end

    @testset "Failed sweeps leave the matrix untouched" begin
        # A sweep that breaks down must not leave D and E half
        # updated: the isotropic case above, but with an explicit
        # shift that makes the very first rotation fail.
        D = zeros(ComplexF64, 3)
        E = ComplexF64[1, im, 0]
        D0, E0 = copy(D), copy(E)
        @test_throws ErrorException SymTridiagonalQL.cullum1996_sweep!(D, E, 0, 0; max_sweep_tries=1)
        @test D == D0
        @test E == E0
    end

    @testset "Cubic shift of an isotropic block" begin
        # Y = Z = 0 in Noble et al., Eq. (16): the cube root of zero
        # was divided by.
        λ = collect(eigvals_3x3(0.0im, 0.0im, 0.0im, 1.0 + 0im, im))
        @test all(isfinite, λ)
        @test all(iszero, λ)
        σ = cubic_shift(0.0im, 0.0im, 0.0im, 1.0 + 0im, im)
        @test isfinite(σ)
    end
end

@testset "Cubic shift agrees with LAPACK" begin
    Random.seed!(4321)
    for n in (3, 4, 10, 30), _ = 1:5
        H = SymTridiagonal(rand(ComplexF64, n), rand(ComplexF64, n-1))
        λ = sort(diag(triql(H; shift_mode=3)), by=z -> (real(z), imag(z)))
        λref = sort(eigvals(Matrix(H)), by=z -> (real(z), imag(z)))
        @test λ ≈ λref
        ee = triql_vectors(H; shift_mode=3)
        @test Matrix(H)*ee.vectors ≈ ee.vectors*Diagonal(ee.values)
    end
end
