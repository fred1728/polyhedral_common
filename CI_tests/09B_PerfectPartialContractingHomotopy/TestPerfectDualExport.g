# Run via TestPerfectDualExport.py, which provides a temporary HAP installation.
OnBreak := function() ForceQuitGap(1); end;
Read("write_perfect_dual_slnz.g");
Read("perfect_dual_slnz.g");
if not IsBound(PerfectDualExportTestDirectory) then
    Error("Run this test through TestPerfectDualExport.py");
fi;
TestPerfectDualExport := function(n)
    local name, path, factory, result, K, R, d, k, H, h, word,
          translateWord, index, original, j, rotation, C, homology;
    name := Concatenation("SL",String(n),"ZperfectDualTest");
    path := Filename(Directory(PerfectDualExportTestDirectory),name);
    # Prove export does not call the object constructor, even indirectly.
    factory := PerfectDualSLNZFromData;
    PerfectDualSLNZFromData := function(arg)
        Error("Exporter must not construct a HAP complex");
    end;
    result := WritePerfectDualSLNZ(n,path);
    PerfectDualSLNZFromData := factory;
    K := ContractibleGcomplex(name);
    if K=fail then Error("HAP could not load the exported complex"); fi;
    R := PerfectDualSLNZ(n);
    if result.cellCounts<>List([0..R!.cellDimension],R!.dimension) then
        Error("Exported cell counts differ");
    fi;
    if Length(K)<>1000 or K!.homotopy<>fail then Error("HAP interface differs"); fi;
    index := function(g)
        local j;
        j := Position(R!.elts,g);
        if j=fail then Add(R!.elts,g); j := Length(R!.elts); fi;
        return j;
    end;
    translateWord := word -> List(word,t -> [t[1],index(K!.elts[t[2]])]);
    for d in [0..R!.cellDimension] do
        if K!.dimension(d)<>R!.dimension(d) then Error("Orbit count differs"); fi;
        for k in [1..K!.dimension(d)] do
            H := K!.stabilizer(d,k);
            if H<>R!.stabilizer(d,k) then Error("Stabilizer differs"); fi;
            rotation := HAP_GCOMPLEX_LIST[d+1][k].TheRotSubgroup;
            for h in Elements(H) do
                j := Position(K!.elts,h);
                if K!.action(d,k,j)<>R!.action(d,k,index(h)) then
                    Error("Orientation character differs");
                fi;
                if (h in rotation)<>(R!.action(d,k,index(h))=1) then
                    Error("Wrong orientation-preserving subgroup");
                fi;
            od;
            if d=0 then
                if K!.boundary(d,k)<>[] then Error("Vertex boundary is nonzero"); fi;
            else
                word := translateWord(K!.boundary(d,k));
                original := R!.boundary(d,k);
                if not IsEmpty(R!.normalForm(d-1,Concatenation(word,
                    List(original,t -> [-t[1],t[2]])))) then
                    Error("Exported oriented boundary differs");
                fi;
                if d>1 and not IsEmpty(R!.normalForm(d-2,R!.chainBoundary(d-1,word))) then
                    Error("Exported boundary squared is nonzero");
                fi;
            fi;
        od;
    od;
    if not ForAll(K!.elts,g -> DeterminantMat(g)=1) then Error("Matrix escaped SL"); fi;
    if n<=3 then
        C := TensorWithIntegers(FreeGResolution(K,5));
        homology := List([0..4],d -> Homology(C,d));
        if n=2 and homology<>[[0],[12],[],[12],[]] then
            Error("Exported SL(2,Z) homology differs");
        fi;
        if n=3 and homology<>[[0],[],[2,2],[12,12],[2]] then
            Error("Exported SL(3,Z) homology differs");
        fi;
    fi;
    Info(InfoPerfectDualSLNZ,1,"Export/load checks passed for SL(",n,",Z)");
end;
SetInfoLevel(InfoPerfectDualSLNZ,1);
for PerfectDualExportRank in [2,3,4] do
    TestPerfectDualExport(PerfectDualExportRank);
od;
QUIT;
