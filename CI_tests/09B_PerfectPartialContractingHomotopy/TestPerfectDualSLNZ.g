# Run from this directory with HAP and PERF_SerialPerfectComputation available.
OnBreak := function() ForceQuitGap(1); end;
Read("perfect_dual_slnz.g");
if not IsBound(PerfectDualTestConstructor) then
    PerfectDualTestConstructor := PerfectDualSLNZ;
fi;
TestPerfectDualSLNZ := function(n)
    local R, index, negate, check, d, k, g, j, term, b, stab,
          EXT, images, t, samples, count, same;
    R := PerfectDualTestConstructor(n);
    check := function(ok,msg) if not ok then Error(msg); fi; end;
    check(R!.homotopy=fail,"Unexpected contracting homotopy");
    negate := w -> List(w,t -> [-t[1],t[2]]);
    index := function(g)
        local j;
        j := Position(R!.elts,g);
        if j=fail then Add(R!.elts,g); j := Length(R!.elts); fi;
        return j;
    end;
    same := function(d,a,b)
        return IsEmpty(R!.normalForm(d,Concatenation(a,negate(b))));
    end;
    samples := Concatenation([One(R!.group)],GeneratorsOfGroup(R!.group));
    Add(samples,samples[2]*samples[3]);
    count := 0;
    for d in [0..R!.cellDimension] do
        for k in [1..R!.dimension(d)] do
            EXT := R!.cellRepresentatives(d)[k];
            check(RankMat(EXT)=n,"A cell is not well-rounded");
            stab := R!.stabilizer(d,k);
            for g in GeneratorsOfGroup(stab) do
                check(DeterminantMat(g)=1,"Stabilizer escaped SL");
                check(Set(Concatenation(EXT*g,-EXT*g))=Set(Concatenation(EXT,-EXT)),
                    "Stabilizer does not preserve the cell");
                j := index(g);
                check(same(d,[[k,j]],[[R!.action(d,k,j)*k,1]]),
                    "Incorrect orientation action");
                check(same(d,[[k,1],[-k,j]],[])=(R!.action(d,k,j)=1),
                    "Orientation relation lost");
                if d>0 then
                    check(same(d-1,R!.chainBoundary(d,[[k,j]]),
                        R!.boundary(d,R!.action(d,k,j)*k)),
                        "Boundary is incompatible with a stabilizer");
                fi;
            od;
            for g in samples do
                j := index(g); term := [k,j];
                b := R!.chainBoundary(d,[term]);
                if d=1 then
                    check(Sum(b,t -> SignInt(t[1]))=0,"Augmentation d is nonzero");
                fi;
                if d>1 then
                    check(IsEmpty(R!.normalForm(d-2,R!.chainBoundary(d-1,b))),
                        "Boundary squared is nonzero");
                fi;
                # Geometric facet containment, independently of orientation.
                if d>0 then
                    for t in b do
                        images := R!.cellRepresentatives(d-1)[AbsInt(t[1])]*R!.elts[t[2]]^-1;
                        check(IsSubset(Set(Concatenation(images,-images)),
                            Set(Concatenation(EXT*g^-1,-EXT*g^-1))),
                            "Dual boundary facet containment failed");
                    od;
                fi;
                count := count+1;
            od;
        od;
    od;
    check(ForAll(R!.elts,g -> DeterminantMat(g)=1),"elts escaped SL");
    Print("SL(",n,",Z): dimensions ",List([0..R!.cellDimension],R!.dimension),
        "; ",count," translated-cell structural checks passed\n");
    return R;
end;

if not IsBound(PerfectDualTestRanks) then PerfectDualTestRanks := [2,3,4]; fi;
for PerfectDualTestRank in PerfectDualTestRanks do
    TestPerfectDualSLNZ(PerfectDualTestRank);;
od;
QUIT;
