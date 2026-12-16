# Run from this directory after building PERF_DualPerfectComputation.
# TestSL3Z1pProjectiveResolution.g covers the original rank-three interface.
OnBreak := function() ForceQuitGap(1); end;
Read("perfect_dual_slnz1p.g");
if not IsBound(PerfectDualTestChamber) then PerfectDualTestChamber := false; fi;

TestEvenRankResolution := function(n,p,m)
    local P, g, d, i, w, b, j, s;
    P := SLnZ1pProjectiveResolution(n,p);
    if P!.rank<>n or P!.prime<>p or Length(P)<>(n-1)*(n+2)/2 or
        GeneratorsOfRingWithOne(P!.coefficientRing)<>[1/m] or
        not 1/m^2 in P!.coefficientRing or 1/7 in P!.coefficientRing then
        Error("Wrong rank, prime, length or coefficient ring");
    fi;
    g := IdentityMat(n);
    g[1][1] := p; g[2][2] := 1/p;
    if not g in GroupOfResolution(P) or IdentityMat(n+1) in P!.group then
        Error("Incorrect SL membership");
    fi;
    j := P!.elementIndex(g);
    if Homology(P,0)<>[0] then Error("Incorrect H_0"); fi;
    if n=2 then
        if not P!.validate() then Error("Rank two validation failed"); fi;
        if p=2 and List([0..2],d -> Homology(P,d))<>[[0],[],[0]] then
            Error("Rank two homology regression");
        fi;
    else
        if P!.dimension(0)<>8 or not ForAny([1..8],i -> Size(P!.stabilizer(0,i))=120) then
            Error("Missing rank four vertex stabilizer");
        fi;
        for i in [1..P!.dimension(1)] do
            if P!.chainBoundary(0,P!.boundary(1,i))<>0 then Error("Nonzero augmentation"); fi;
        od;
        # Test all vertical orbits in one vertex column.
        for d in [2..6] do
            for i in [1..P!.stabilizerModels[1][1]!.dimension(d)] do
                w := [rec(orbit := i,eltIndex := j,coefficient := 1/m)];
                b := P!.chainBoundary(d,w);
                if P!.chainBoundary(d-1,b)<>[] then Error("Nonzero vertical d^2"); fi;
            od;
        od;
        # A triangle exercises the second correction. The optional chamber
        # check also computes a much larger lift for the third correction.
        for s in [2,3] do
            if s=3 and not PerfectDualTestChamber then break; fi;
            i := First([1..P!.dimension(s)],k -> P!.bidegree(s,k)=[s,0]);
            Print("Checking the boundary of orbit ",i," in degree ",s,"\n");
            if P!.chainBoundary(s-1,P!.boundary(s,i))<>[] then
                Error("Nonzero total d^2 in degree ",s);
            fi;
        od;
    fi;
    Print("Passed SL(",n,",Z[1/",p,"]) checks\n");
end;

TestEvenRankResolution(2,2,6);
TestEvenRankResolution(2,3,6);
TestEvenRankResolution(4,2,30);
QUIT;
