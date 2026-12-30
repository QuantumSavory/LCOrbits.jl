@testitem "Schmidt bounds" begin

using LCOrbits

@test sort(lcorbits_full(4).schmidtmin) == [1, 2]
@test maximum(lcorbits_summary(5).schmidtmax) == 3

end
