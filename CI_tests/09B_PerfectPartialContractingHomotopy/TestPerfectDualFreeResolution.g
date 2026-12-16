# Exercise the actual HAP consumer, including differentials over ZG.
# Run from this directory with the same GAP package path as the other tests.
OnBreak := function() ForceQuitGap(1); end;
Read("perfect_dual_slnz.g");
Read("perfect_dual_slnz_wrappers.g");
TestPerfectDualFreeResolution := function(constructor,n,N)
    local R, F, C, d, k, a, b, coefficients, key, value, keys, H,
          index, g, h, j, sign, P, originalLength;
    R := constructor(n);
    index := function(g)
        local j;
        j := Position(R!.elts,g);
        if j=fail then Add(R!.elts,g); j := Length(R!.elts); fi;
        return j;
    end;
    # The extended character must satisfy alpha(g*h)=alpha(g)*chi(h).
    # These g include elements moving the representative to another cell.
    for d in [0..R!.cellDimension] do
        for k in [1..R!.dimension(d)] do
            for g in GeneratorsOfGroup(R!.group) do
                j := index(g); sign := R!.action(d,k,j);
                if not sign in [-1,1] then Error("Invalid action sign"); fi;
                for h in GeneratorsOfGroup(R!.stabilizer(d,k)) do
                    if R!.action(d,k,index(g*h)) <>
                        sign*R!.action(d,k,index(h)) then
                        Error("Extended orientation character is inconsistent");
                    fi;
                od;
            od;
        od;
    od;
    originalLength := Length(R);
    if originalLength<>Maximum(n*(n-1)/2,1000) or
        ForAny([n*(n-1)/2+1..originalLength],d -> R!.dimension(d)<>0) then
        Error("Incorrect zero extension of the cellular resolution");
    fi;
    F := FreeGResolution(R,N);
    if Length(F)<>N or Length(R)<>originalLength then
        Error("Free resolution length or original object changed incorrectly");
    fi;
    # Check d*d=0 BEFORE tensoring: keep every group matrix coefficient.
    for d in [2..N] do
        for k in [1..F!.dimension(d)] do
            coefficients := NewDictionary([],true); keys := [];
            for a in F!.boundary(d,k) do
                for b in F!.boundary(d-1,a[1]) do
                    key := [AbsInt(b[1]), F!.elts[a[2]]*F!.elts[b[2]]];
                    MakeImmutable(key);
                    value := LookupDictionary(coefficients,key);
                    if value=fail then value := 0; Add(keys,key); fi;
                    AddDictionary(coefficients,key,value+SignInt(b[1]));
                od;
            od;
            if ForAny(keys,key -> LookupDictionary(coefficients,key)<>0) then
                Error("Free resolution boundary squared is nonzero");
            fi;
        od;
    od;
    C := TensorWithIntegers(F);
    H := List([0..4],d -> Homology(C,d));
    if H[1]<>[0] then Error("Incorrect H_0"); fi;
    if n=2 and H<>[[0],[12],[],[12],[]] then
        Error("Incorrect SL(2,Z) homology");
    fi;
    if n=3 and H[2]<>[] then Error("SL(3,Z) should have trivial H_1"); fi;
    # Also retain the user's direct FreeGResolution call as a regression.
    P := TensorWithIntegers(FreeGResolution(R,7));
    if Length(P)<>Minimum(7,originalLength) or
        List([0..Minimum(2,originalLength-1)],d -> Homology(P,d)) <>
        H{[1..Minimum(2,originalLength-1)+1]} then
        Error("Direct FreeGResolution regression");
    fi;
    Info(InfoPerfectDualSLNZ,1,"SL(",n,",Z), free length ",N,
        ": group-ring boundary checks passed; H_0 through H_4 = ",H);
    return H;
end;
SetInfoLevel(InfoPerfectDualSLNZ,1);
TestPerfectDualFreeResolution(PerfectDualSLNZ,2,5);;
TestPerfectDualFreeResolution(PerfectDualSLNZ,3,7);;
TestPerfectDualFreeResolution(PerfectDualSLNZWrappers,3,5);;
QUIT;
