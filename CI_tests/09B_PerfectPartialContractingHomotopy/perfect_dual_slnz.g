# Like ContractibleGcomplex, record zero modules through degree 1000 by default.
# Use FreeGResolution(R,N) directly; an optional second argument overrides the length.
# Cached backend version. Run from CI_tests/09B_PerfectContractingHomotopy.
# Read("perfect_dual_slnz.g"); R := PerfectDualSLNZ(3);
if not IsBound(PerfectDualSLNZFromData) then
    Read("perfect_dual_slnz_common.g");
fi;
if not IsBound(PerfectDualSLNZCachedData) then
    Read("perfect_dual_slnz_cached.g");
fi;

PerfectDualSLNZ := function(n, requestedLength...)
    return CallFuncList(PerfectDualSLNZFromData,
        Concatenation([n,PerfectDualSLNZCachedData(n)],requestedLength));
end;
