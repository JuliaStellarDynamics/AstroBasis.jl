@testset "razorthinbases" begin
    @testset "CB72" begin
        test_common_interface(CB72Basis(; generic...); dimension=2, name="CB72",
                              rmap=tanmap, weight=discweight)

        @testset "specific" begin
            # regression values
            basis = CB72Basis(lmax=ltest,nradial=nradial,G=G, rb=rb)
            @test getDln(basis,ltest,1,rb) == 0.0
            @test getDln(basis,ltest,nradial-1,rb) ≈ 0.33126698841066865 atol=1e-6
            @test getUln(basis,ltest,nradial-1,rb) ≈ -0.3202172114362374 atol=1e-6
            tabUl!(basis,0,rb)
            @test basis.tabUl[1] == -1.0
            tabDl!(basis,0,rb)
            @test basis.tabDl[2] == 0

            # comparison with the recurrence relations of Clutton-Brock (1972):
            # φ_0^0 (4.3), φ_0^m (4.4), φ_n^m (4.9) [(4.6) is its n = 1 case], μ_n^m (3.14),
            # biorthonormality integral I_n^m (2.19), U = -r^m φ (2.22), D = r^m μ / 2π (2.23)
            G72, rb72, lmax72, nr72 = 2.0, 1.5, 8, 11
            function φCB72(m, x, N)     # φ_n^m(x) for 0 ≤ n ≤ N-1
                φ0 = 1 / sqrt(1 + x^2)                          # (4.3)
                for mm = 1:m
                    φ0 *= (2mm - 1) / (1 + x^2)                 # (4.4)
                end
                ρ = (x^2 - 1) / (x^2 + 1)
                φ = zeros(N); φ[1] = φ0
                for n = 1:N-1                                   # (4.9), with φ_{-1} = 0
                    φ[n+1] = (2 + (2m - 1)/n) * ρ * φ[n] - (n ≥ 2 ? (1 + (2m - 1)/n) * φ[n-1] : 0.0)
                end
                return φ
            end
            μCB72(m, x, N) = (φ1 = φCB72(m + 1, x, N); [φ1[n+1] - (n ≥ 2 ? φ1[n-1] : 0.0) for n = 0:N-1])   # (3.14)
            # 1/sqrt(|I_n^m|) = 2^(m+1/2) sqrt(n!/(n+2m)!), from (2.19)
            norm72(m, n) = 2.0^(m + 0.5) / sqrt(prod(Float64(n+1):Float64(n+2m); init=1.0))
            basis = CB72Basis(lmax=lmax72, nradial=nr72, G=G72, rb=rb72)
            maxdiff = 0.0
            for l = 0:lmax72, r in (0.05, 0.7, 1.5, 4.0, 30.0)
                x = r / rb72
                Uref = [-sqrt(G72/rb72) * norm72(l, n) * x^l * φCB72(l, x, nr72)[n+1] for n = 0:nr72-1]
                Dref = [norm72(l, n) / (2π * sqrt(G72 * rb72^3)) * x^l * μCB72(l, x, nr72)[n+1] for n = 0:nr72-1]
                tabUl!(basis, l, r); tabDl!(basis, l, r)
                for (vals, ref) in ((basis.tabUl, Uref), (basis.tabDl, Dref),
                                    ([getUln(basis, l, n, r) for n = 0:nr72-1], Uref),
                                    ([getDln(basis, l, n, r) for n = 0:nr72-1], Dref))
                    maxdiff = max(maxdiff, maximum(abs, vals - ref) / maximum(abs, ref))
                end
            end
            @test maxdiff < 1e-12

            # high azimuthal numbers ((2l-1)!! overflows 64-bit integers for l ≥ 18)
            basis = CB72Basis(lmax=25, nradial=6)
            for l in (17, 18, 25)
                @test biorthoerror(gram(basis, l, tanmap, discweight)) < 1e-12
            end
        end
    end

    @testset "Kalnajs76" begin
        # the density vanishes beyond rb: the biorthonormality integral is over [0, rb]
        test_common_interface(K76Basis(; generic...); dimension=2, name="K76",
                              rmap=compactmap, weight=discweight, densitysupport=generic.rb)

        @testset "specific" begin
            # regression values
            basis = K76Basis(lmax=ltest,nradial=nradial,G=G, rb=rb)
            @test getDln(basis,ltest,1,rb) == 0.0
            @test getDln(basis,ltest,nradial-1,rb) == 0.0
            @test getUln(basis,ltest,nradial-1,rb) ≈ -0.3167679231608087 atol=1e-6
            tabUl!(basis,0,rb)
            @test basis.tabUl[1] ≈ -0.8580855308097834 atol=1e-12
            tabDl!(basis,0,rb)
            @test basis.tabDl[1] == 0
            # potential beyond rb: computed (exterior=1, default) or truncated (exterior=0)
            @test getUln(basis,0,0,2rb) < 0.0
            @test getUln(K76Basis(lmax=ltest,nradial=nradial,G=G, rb=rb, exterior=0),0,0,2rb) == 0.0
            # biorthonormality at high radial orders and Kalnajs indices
            @test biorthoerror(gram(K76Basis(lmax=2, nradial=60, kKA=4, exterior=0), 2, compactmap, discweight)) < 1e-12
        end
    end
end
