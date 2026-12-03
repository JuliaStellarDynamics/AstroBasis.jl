@testset "sphericalbases" begin
    @testset "CB73" begin
        # @FIXME tabDl! disagrees with getDln for n ≥ 2
        test_common_interface(CB73Basis(; generic...); dimension=3, name="CB73",
                              rmap=tanmap, weight=sphericalweight, brokentabD=true)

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
        # @FIXME tabDl! disagrees with getDln for n ≥ 2
        # @FIXME the elements are not biorthogonal (n, n+2 couplings)
        test_common_interface(HernquistBasis(; generic...); dimension=3, name="Hernquist",
                              rmap=tan2map, weight=sphericalweight, brokentabD=true, brokenortho=true)

        @testset "specific" begin
            # Gegenbauer polynomial (non)recursions
            @test AstroBasis._ClnHernquist(1.0,0,1.0) == 1.0
            @test AstroBasis._ClnHernquist(1.0,1,1.0) == 2.0
            # regression values
            basis = HernquistBasis(lmax=ltest,nradial=nradial,G=G, rb=rb)
            @test getDln(basis,ltest,nradial-1,rb) ≈ 1.552003244163087 atol=1e-6
            @test getUln(basis,ltest,nradial-1,rb) ≈ -0.8668021315929388 atol=1e-6
            tabUl!(basis,0,rb)
            @test basis.tabUl[2] == 0
            tabDl!(basis,0,rb)
            @test basis.tabDl[2] == 0
        end
    end
end
