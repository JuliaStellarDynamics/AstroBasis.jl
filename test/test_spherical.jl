@testset "sphericalbases" begin
    @testset "CB73" begin
        test_common_interface(CB73Basis(; generic...); dimension=3, name="CB73",
                              rmap=tanmap, weight=sphericalweight)

        @testset "specific" begin
            # Gegenbauer polynomial (non)recursions
            @test AstroBasis._ClnCB73(1.0,0,1.0) == 1.0
            @test AstroBasis._ClnCB73(1.0,1,1.0) == 2.0
            # regression values
            basis = CB73Basis(lmax=ltest,nradial=nradial,G=G, rb=rb)
            @test getDln(basis,ltest,nradial-1,rb) ≈ 1.6230683210206467 atol=1e-6
            @test getUln(basis,ltest,nradial-1,rb) ≈ -0.418381088294792 atol=1e-6
            tabUl!(basis,0,rb)
            @test basis.tabUl[2] == 0
            tabDl!(basis,0,rb)
            @test basis.tabDl[2] == 0
            # backward compatibility
            @test AstroBasis.GetParameters(basis)["name"] == "CB73"
            # parameters writing
            tmpfile = tempname() * ".h5"
            AstroBasis.WriteParameters(tmpfile,basis,"w")
            @test isfile(tmpfile)
            rm(tmpfile)
        end
    end

    @testset "Hernquist" begin
        test_common_interface(HernquistBasis(; generic...); dimension=3, name="Hernquist",
                              rmap=tan2map, weight=sphericalweight)

        @testset "specific" begin
            # Gegenbauer polynomial (non)recursions
            @test AstroBasis._ClnHernquist(1.0,0,1.0) == 1.0
            @test AstroBasis._ClnHernquist(1.0,1,1.0) == 2.0
            # regression values
            basis = HernquistBasis(lmax=ltest,nradial=nradial,G=G, rb=rb)
            @test getDln(basis,ltest,nradial-1,rb) ≈ 0.8173582220160802 atol=1e-6
            @test getUln(basis,ltest,nradial-1,rb) ≈ -0.45649894855767686 atol=1e-6
            tabUl!(basis,0,rb)
            @test basis.tabUl[2] == 0
            tabDl!(basis,0,rb)
            @test basis.tabDl[2] == 0
        end
    end

    @testset "Zhao" begin
        # member of the family which is neither CB73 (α=1/2) nor Hernquist (α=1)
        alpha = 1.5
        test_common_interface(ZhaoBasis(; generic..., alpha=alpha); dimension=3, name="Zhao",
                              rmap=zhaomap(alpha), weight=sphericalweight)

        @testset "specific" begin
            # regression values
            basis = ZhaoBasis(lmax=ltest,nradial=nradial,G=G, rb=rb, alpha=alpha)
            @test getparameters(basis)["alpha"] == alpha
            @test getDln(basis,ltest,nradial-1,rb) ≈ 0.5868797358868345 atol=1e-6
            @test getUln(basis,ltest,nradial-1,rb) ≈ -0.4617358915123527 atol=1e-6
            tabUl!(basis,0,rb)
            @test basis.tabUl[2] == 0
            tabDl!(basis,0,rb)
            @test basis.tabDl[2] == 0
            # α = 1/2 and α = 1 members are the CB73 and Hernquist bases
            for (a, B) in ((0.5, CB73Basis), (1.0, HernquistBasis))
                zhao, ref = ZhaoBasis(; generic..., alpha=a), B(; generic...)
                @test all(getUln(zhao,l,n,r) ≈ getUln(ref,l,n,r) && getDln(zhao,l,n,r) ≈ getDln(ref,l,n,r)
                          for l = 0:generic.lmax, n = 0:generic.nradial-1, r in (0.1, 1.0, 4.0))
            end
            # shape parameter must be positive
            @test_throws ArgumentError ZhaoBasis(alpha=0.0)
            @test_throws ArgumentError ZhaoBasis(alpha=-1.0)
        end
    end
end
