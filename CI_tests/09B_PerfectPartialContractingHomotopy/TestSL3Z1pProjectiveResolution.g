# Run from this directory after building PERF_DualPerfectComputation.
OnBreak := function() ForceQuitGap(1); end;
Read("perfect_dual_slnz1p.g");

TestSL3Z1pProjectiveResolution := function(p)
    local P, dimensions, d, i, components, averaged, g, translate, homology;
    P := SL3Z1pProjectiveResolution(p);
    dimensions := List([0..Length(P)],P!.dimension);
    if Length(P)<>5 or ForAny(dimensions,x -> x=0) then
        Error("Expected a complete five-dimensional resolution");
    fi;
    if not IsIdenticalObj(GroupOfResolution(P),P!.building!.group) or
        GeneratorsOfRingWithOne(P!.coefficientRing)<>[1/6] or
        not 1/24 in P!.coefficientRing or 1/5 in P!.coefficientRing then
        Error("Incorrect group or coefficient ring");
    fi;
    Print("Checking SL(3,Z[1/",p,"]) through degree ",Length(P),"\n");
    if not P!.validate() then Error("Verification of the total boundary failed"); fi;
    if not ForAll(P!.elts,g -> g in P!.group) then
        Error("A boundary translate is outside SL(3,Z[1/p])");
    fi;
    components := false;
    averaged := false;
    for d in [1..Length(P)] do
        for i in [1..P!.dimension(d)] do
            averaged := averaged or ForAny(P!.boundary(d,i),t -> not IsInt(t.coefficient));
            if P!.bidegree(d,i)[1]=2 and not IsEmpty(P!.component(2,d,i)) then
                components := true;
            fi;
        od;
    od;
    if not averaged or not components then Error("Higher lifts were not exercised"); fi;

    # Check d^2 on a translate outside the integral subgroup as well.
    g := DiagonalMat([p,1/p,1]);
    translate := P!.elementIndex(g);
    for d in [2..Length(P)] do
        if P!.chainBoundary(d-1,P!.chainBoundary(d,[
            rec(orbit := 1, eltIndex := translate, coefficient := 1/24)]))<>[] then
            Error("Boundary squared is nonzero on a translated chain");
        fi;
    od;
    homology := List([0..Length(P)],d -> Homology(P,d));
    if homology[1]<>[0] or homology[2]<>[] then Error("Incorrect H_0 or H_1"); fi;
    if p=2 and (dimensions<>[3,9,18,24,18,6] or
        homology<>[[0],[],[],[],[],[0]]) then Error("Rank-three p=2 regression"); fi;
    Print("SL(3,Z[1/",p,"]) localized homology ",homology,"\n");
end;

if not IsBound(PerfectDualTestPrimes) then PerfectDualTestPrimes := [2]; fi;
for p in PerfectDualTestPrimes do TestSL3Z1pProjectiveResolution(p); od;
QUIT;
