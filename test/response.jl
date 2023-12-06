using Seis
using Test

@testset "Responses" begin
    @testset "PolesZerosResponse" begin
        @testset "Constructors" begin
            @testset "Keyword constructor" begin
                let poles = rand(Complex{Float64}, 5), zeros = rand(Complex{Float64}, 2), gain = 2
                    @test PolesZerosResponse(poles, zeros, gain) ==
                        PolesZerosResponse(poles=poles, zeros=zeros, gain=gain)
                end
            end

            @testset "Integer zeros" begin
                let poles = rand(Complex{Float32}, 4), nzeros = 2, zeros = zeros(Complex{Float32}, nzeros), gain = 5
                    @test PolesZerosResponse(poles, zeros, gain) ==
                        PolesZerosResponse(poles, nzeros, gain)
                end
            end
        end

        @testset "frequency_response" begin
            paz = PolesZerosResponse([-22.211059 + 22.217768im, -22.211059 - 22.217768im], 2, 76.7)
            @test frequency_response(paz, 100) ≈ 76.50788737312263 + 5.422664037871814im
        end
    end

    @testset "FrequencyAmplitudePhase" begin
        @testset "Constructors" begin
            @testset "Construction errors" begin
                @test_throws ArgumentError FrequencyAmplitudePhase([1], [1, 2], [0, 1])
                @test_throws ArgumentError FrequencyAmplitudePhase([1, 2], [1, 2], [0])
                @test_throws ArgumentError FrequencyAmplitudePhase([2, 1], [1, 2], [20, 30])
                @test_throws ArgumentError FrequencyAmplitudePhase([-1, 1], [1, 2], [20, 30])
            end

            @testset "Keyword constructor" begin
                let n=5, fs=sort(rand(n)), amps=rand(n), phases=rand(n)
                    @test FrequencyAmplitudePhase(fs, amps, phases) ==
                        FrequencyAmplitudePhase(frequencies=fs, amplitudes=amps, phases=phases)
                end
            end
        end

        @testset "frequency_response" begin
            let fap = FrequencyAmplitudePhase([0, 1, 2], [0, 2, 1], [0, 90, 350])
                @test frequency_response(fap, 1) ≈ 2im
                @test frequency_response(fap, 0.5) ≈ 1*(cosd(45) + im*sind(45))
                @test frequency_response(fap, 1.5) ≈ 1.5*(cosd(40) + im*sind(40))
            end

            let fap = @test_logs (
                    :warn,
                    "Negative or zero amplitudes provided to FrequencyAmplitudePhase constructor, which may cause problems.  Consider converting to absolute values and shifting the phase instead"
                ) FrequencyAmplitudePhase([10, 20, 50], [-1, -0.5, 2], [-200, 341, 0])

                @testset "Linear interpolation" begin
                    @test frequency_response(fap, 11) ≈ -0.95*(cispi(142.1/180))
                    @test frequency_response(fap, 11) ==
                        frequency_response(fap, 11; interpolation=:linear)
                end

                @testset "log10 interpolation" begin
                    @test_throws DomainError frequency_response(fap, 15; interpolation=:log10)
                    fap2 = FrequencyAmplitudePhase([1, 100, 1000], [0.1, 10, 1000], [350, 10, 30])
                    @test frequency_response(fap2, 10) ≈ 1*cispi((-10 + 2/1.1)/180)
                end
            end
        end
    end

    @testset "Utils" begin
        @testset "_log10_interpolation" begin
            @test Seis._log10_interpolation(10, 1000, 0.1, 0.001, 100) ≈ 0.01
            @test Seis._log10_interpolation(0.1, 0.001, 100, 1000, 0.01) ≈ 100*√10
        end
    end
end
