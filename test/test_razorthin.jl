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
