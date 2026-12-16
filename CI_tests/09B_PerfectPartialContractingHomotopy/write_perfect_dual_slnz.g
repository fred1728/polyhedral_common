# Run from CI_tests/09B_PerfectContractingHomotopy:
# Read("write_perfect_dual_slnz.g");
# WritePerfectDualSLNZ(3,"SL3ZperfectDual");
# Install the resulting file in HAP's lib/Perturbations/Gcomplexes directory,
# then use ContractibleGcomplex("SL3ZperfectDual") in a fresh GAP session.
# This writes cell records, without constructing a HAP complex or resolution.
if not IsBound(PerfectDualSLNZCachedData) then
    Read("perfect_dual_slnz_cached.g");
fi;

WritePerfectDualSLNZ := function(n,filename)
    local source, one, reflection, levels, orbitMaps, kernelOfSign,
          generators, d, i, H, Hplus, reverser, translations, t, S, B,
          orientationSign, rotations, entry, map, word, term, y, target,
          index, sign, matrix, output, counts, writeGroup;
    if not IsInt(n) or n<2 then Error("n must be an integer >= 2"); fi;
    if not IsString(filename) or IsEmpty(filename) then
        Error("Expected a nonempty output filename");
    fi;
    if IsExistingFile(filename) then Error("Output file already exists: ",filename); fi;

    # The same GL cell geometry used by both existing constructors.
    # Reuse one enumeration cache and batch stabilizers by degree.
    source := PerfectDualGLNZCellData(n,PerfectDualSLNZCachedData(n));
    one := IdentityMat(n); reflection := source.reflection;
    levels := []; orbitMaps := [];
    generators := function(H)
        local gens;
        gens := GeneratorsOfGroup(H);
        if IsEmpty(gens) then return [one]; fi;
        return gens;
    end;
    kernelOfSign := function(H,character)
        local gens, images, hom, kernel;
        gens := generators(H);
        images := List(gens,function(g)
            if character(g)=1 then return (); fi;
            return (1,2);
        end);
        if ForAll(images,g -> g=()) then return H; fi;
        hom := GroupHomomorphismByImages(H,Group((1,2)),gens,images);
        if hom=fail then Error("Orientation/determinant is not a character"); fi;
        kernel := Kernel(hom); SetIsFinite(kernel,true);
        return kernel;
    end;

    # Since SL has index two in GL, a GL cell orbit splits precisely when
    # its stabilizer has no determinant-minus-one element. Representatives
    # of a split orbit are the original cell and its reflection translate.
    for d in [0..source.cellDimension] do
        levels[d+1] := []; orbitMaps[d+1] := [];
        for i in [1..source.dimension(d)] do
            H := source.stabilizer(d,i);
            Hplus := kernelOfSign(H,DeterminantMat);
            reverser := First(generators(H),g -> DeterminantMat(g)=-1);
            translations := [one];
            if reverser=fail then Add(translations,reflection); fi;
            map := rec(positive := Length(levels[d+1])+1, reverser := reverser);
            orbitMaps[d+1][i] := map;
            for t in translations do
                S := Group(List(generators(Hplus),h -> t*h*t^-1));
                SetIsFinite(S,true);
                B := source.transport(source.tangents[d+1][i],t);
                orientationSign := h -> source.orientation(source.transport(B,h),B);
                rotations := kernelOfSign(S,orientationSign);
                Add(levels[d+1],rec(
                    originalCell := i, translate := t,
                    TheMatrixStab := S, TheRotSubgroup := rotations,
                    BoundaryImage := rec(ListIFace := [], ListSign := [], ListElt := [])
                ));
            od;
            if reverser=fail then map.negative := Length(levels[d+1]); fi;
        od;
    od;

    # Rewrite each GL boundary term y*e in an SL orbit as h*(t*e).
    # If det(y)=-1 and the target orbit does not split, use its reversing
    # stabilizer s: y*e = chi(s)*(y*s^-1)*e. Keep that orientation sign.
    for d in [1..source.cellDimension] do
        for entry in levels[d+1] do
            word := source.boundary(d,entry.originalCell);
            for term in word do
                y := entry.translate*source.elts[term[2]];
                target := orbitMaps[d][AbsInt(term[1])];
                sign := SignInt(term[1]); index := target.positive;
                if DeterminantMat(y)=1 then
                    matrix := y;
                elif target.reverser=fail then
                    index := target.negative; matrix := y*reflection^-1;
                else
                    matrix := y*target.reverser^-1;
                    sign := sign*source.action(d-1,AbsInt(term[1]),
                        source.elementIndex(source.elts,target.reverser));
                fi;
                Add(entry.BoundaryImage.ListIFace,index);
                Add(entry.BoundaryImage.ListSign,sign);
                Add(entry.BoundaryImage.ListElt,matrix);
            od;
        od;
    od;

    # All geometry is computed before opening the destination file.
    # Serialize generator matrices explicitly: GAP's display of a group
    # can contain a name rather than a self-contained GAP expression.
    output := OutputTextFile(filename,false);
    if output=fail then Error("Cannot open output file: ",filename); fi;
    SetPrintFormattingStatus(output,false);
    writeGroup := function(H)
        AppendTo(output,"Group(",generators(H),")");
    end;
    AppendTo(output,"# Dual well-rounded cell complex for SL(",n,",Z).\n",
        "# Generated by WritePerfectDualSLNZ; no PERFCOMP dependency when loaded.\n",
        "# ListElt uses left-action matrices, so HAP must not invert them.\n",
        "HAP_GCOMPLEX_SETUP := [false];\nHAP_GCOMPLEX_LIST := [\n");
    for d in [0..source.cellDimension] do
        if d>0 then AppendTo(output,",\n"); fi;
        AppendTo(output,"# Degree ",d,"\n[\n");
        for i in [1..Length(levels[d+1])] do
            if i>1 then AppendTo(output,",\n"); fi;
            entry := levels[d+1][i];
            AppendTo(output,"rec(TheMatrixStab := "); writeGroup(entry.TheMatrixStab);
            AppendTo(output,",\nTheRotSubgroup := "); writeGroup(entry.TheRotSubgroup);
            AppendTo(output,",\nBoundaryImage := ",entry.BoundaryImage,")");
        od;
        AppendTo(output,"\n]");
    od;
    AppendTo(output,"\n];\n",
        "CallFuncList(function()\n  local level, cell;\n",
        "  for level in HAP_GCOMPLEX_LIST do\n    for cell in level do\n",
        "      SetIsFinite(cell.TheMatrixStab,true);\n",
        "      SetIsFinite(cell.TheRotSubgroup,true);\n",
        "    od;\n  od;\nend,[]);\n");
    CloseStream(output);
    counts := List(levels,Length);
    Info(InfoPerfectDualSLNZ,1,"Wrote ",filename,"; cell counts ",counts);
    return rec(filename := filename, rank := n, cellCounts := counts);
end;
