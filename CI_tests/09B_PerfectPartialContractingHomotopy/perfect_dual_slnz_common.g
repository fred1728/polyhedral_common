# Shared dual orientations, SL restriction, and HAP chain operations.
# Backend access is supplied by the data record; no executable is called here.
if LoadPackage("hap") <> true then Error("HAP is required"); fi;
if not IsBound(PERFCOMP_get_cells) then
    CallFuncList(function()
        local saved;
        saved := OnBreak;
        Read("../common.g");
        OnBreak := saved;
        Read("../access_points.g");
    end, []);
fi;

# Avoid undecidable/general matrix-group membership machinery for SL(n,Z).
if not IsBound(PerfectDualSLDegree) then
    DeclareAttribute("PerfectDualSLDegree", IsGroup);
    InstallMethod(\in, [IsMatrix, IsGroup and HasPerfectDualSLDegree],
        function(g, G)
            local n;
            n := PerfectDualSLDegree(G);
            return Length(g)=n and ForAll(g, row -> Length(row)=n)
                and ForAll(Concatenation(g), IsInt) and DeterminantMat(g)=1;
        end);
fi;

if not IsBound(InfoPerfectDualSLNZ) then
    DeclareInfoClass("InfoPerfectDualSLNZ");
fi;

PerfectDualTangentOrientations := function(n)
    local pairs, pack, unpack, evaluate, tangent, transport, orientation;
    pairs := Concatenation(List([1..n], i -> List([i..n], j -> [i,j])));
    pack := Q -> List(pairs, p -> Q[p[1]][p[2]]);
    unpack := function(v)
        local Q, k, p;
        Q := NullMat(n,n);
        for k in [1..Length(pairs)] do
            p := pairs[k]; Q[p[1]][p[2]] := v[k]; Q[p[2]][p[1]] := v[k];
        od;
        return Q;
    end;
    evaluate := v -> List(pairs, function(p)
        if p[1]=p[2] then return v[p[1]]^2; fi;
        return 2*v[p[1]]*v[p[2]];
    end);
    tangent := EXT -> NullspaceMat(TransposedMat(List(EXT,evaluate)));
    # Left action g on forms: Q -> g Q g^t; on row vectors: EXT -> EXT/g.
    transport := function(B,g)
        return List(B, v -> pack(g*unpack(v)*TransposedMat(g)));
    end;
    orientation := function(B,C)
        local coordinates, determinant;
        if IsEmpty(B) then return 1; fi;
        coordinates := List(B, v -> SolutionMat(C,v));
        if fail in coordinates then Error("Incompatible tangent spaces"); fi;
        determinant := DeterminantMat(coordinates);
        if determinant=0 then Error("Degenerate cell orientation"); fi;
        return SignInt(determinant);
    end;
    return rec(evaluate := evaluate, tangent := tangent, transport := transport,
        orientation := orientation);
end;

# Maintain an index even when HAP code appends directly to the element list.
PerfectDualMatrixIndex := function(elts)
    local positions, indexed;
    positions := NewDictionary(elts[1],true);
    indexed := 0;
    return function(g)
        local pos;
        while indexed<Length(elts) do
            indexed := indexed+1;
            AddDictionary(positions,elts[indexed],indexed);
        od;
        pos := LookupDictionary(positions,g);
        if pos=fail then
            Add(elts,g);
            indexed := indexed+1;
            AddDictionary(positions,g,indexed);
            pos := indexed;
        fi;
        return pos;
    end;
end;

PerfectDualGLNZCellData := function(n, data)
    local one, geometry, evaluate, tangent, transport, orientation, counts,
          top, glcells, upper, tangents, stabs, boundaries, prepare, glElts,
          eltIndex, indexCaches, glBoundary, glAction, G, K, e, cycle, reflection, i;
    if not IsInt(n) or n<2 then Error("n must be an integer >= 2"); fi;
    one := IdentityMat(n);
    geometry := PerfectDualTangentOrientations(n);
    evaluate := geometry.evaluate;
    tangent := geometry.tangent;
    transport := geometry.transport;
    orientation := geometry.orientation;

    counts := data.counts();
    top := Maximum(Filtered([1..Length(counts)],i -> counts[i]<>0))-1;
    if top<>n*(n-1)/2 then Error("Unexpected well-rounded complex dimension"); fi;
    glcells := []; upper := []; tangents := []; stabs := []; boundaries := [];
    prepare := function(d)
        local H;
        if IsBound(glcells[d+1]) then return; fi;
        glcells[d+1] := data.cells(d);
        tangents[d+1] := List(glcells[d+1],tangent);
        if not ForAll(tangents[d+1], B -> Length(B)=d) then
            Error("PERFCOMP index does not match dual dimension");
        fi;
        stabs[d+1] := data.stabilizers(glcells[d+1]);
        for H in stabs[d+1] do SetIsFinite(H,true); od;
        if d>0 then upper[d+1] := data.upper(d); fi;
        boundaries[d+1] := [];
    end;
    glElts := [one];
    indexCaches := [];
    eltIndex := function(elts,g)
        local cache;
        cache := First(indexCaches,c -> IsIdenticalObj(c.elts,elts));
        if cache=fail then
            cache := rec(elts := elts, index := PerfectDualMatrixIndex(elts));
            Add(indexCaches,cache);
        fi;
        return cache.index(g);
    end;
    glBoundary := function(d,k)
        local i, entry, B, C, coeff, v, a, sign, word;
        prepare(d); i := AbsInt(k);
        if d=0 then return []; fi;
        if not IsBound(boundaries[d+1][i]) then
            prepare(d-1); B := tangents[d+1][i]; word := [];
            for entry in upper[d+1][i].ListMap do
                C := transport(tangents[d][entry.jOrb],entry.M^-1);
                # A new minimum imposes v Q v^t >= 1. Its outward normal
                # points toward decreasing evaluation. B and C orient the
                # parent and translated facet, respectively.
                v := First(glcells[d][entry.jOrb]*entry.M,
                    v -> ForAny(B,b -> b*evaluate(v)<>0));
                if v=fail then Error("Upper incidence is not a facet"); fi;
                a := evaluate(v);
                coeff := First(B,b -> b*a<>0);
                coeff := -SignInt(coeff*a)*coeff;
                sign := orientation(Concatenation([coeff],C),B);
                Add(word,[sign*entry.jOrb,eltIndex(glElts,entry.M^-1)]);
            od;
            boundaries[d+1][i] := word;
        fi;
        return List(boundaries[d+1][i],t -> [SignInt(k)*t[1],t[2]]);
    end;
    glAction := function(d,k,j)
        prepare(d);
        return orientation(transport(tangents[d+1][AbsInt(k)],glElts[j]),
            tangents[d+1][AbsInt(k)]);
    end;
    # Elementary transvection and a signed cycle generate SL(n,Z).
    e := StructuralCopy(one); e[1][2] := 1;
    cycle := NullMat(n,n);
    for i in [1..n-1] do cycle[i][i+1] := 1; od;
    cycle[n][1] := (-1)^(n-1);
    reflection := StructuralCopy(one); reflection[1][1] := -1;
    K := Group([e,cycle]); SetPerfectDualSLDegree(K,n); SetIsFinite(K,false);
    G := Group([e,cycle,reflection]); SetIsFinite(G,false);
    # Plain cell data: no HAP complex or resolution is constructed here.
    return rec(
        group := G, subgroup := K, reflection := reflection,
        elts := glElts, cells := glcells, tangents := tangents,
        orientation := orientation, transport := transport,
        elementIndex := eltIndex, cellDimension := top,
        dimension := function(d)
            if not IsInt(d) or d<0 or d>top then return 0; fi;
            return counts[d+1];
        end,
        boundary := glBoundary,
        stabilizer := function(d,k) prepare(d); return stabs[d+1][AbsInt(k)]; end,
        action := glAction
    );
end;

PerfectDualSLNZFromData := function(n, data, requestedLength...)
    local source, one, top, recordedLength, glcells, tangents, glElts,
          orientation, transport, eltIndex, GL, K, R, restrictedStabilizer,
          stabilizerAction, actionCache, cells, dictionaries, registrations,
          representatives, register, normal, expand, differential, restrictResolution;
    if Length(requestedLength)>1 or
        (Length(requestedLength)=1 and
         (not IsInt(requestedLength[1]) or requestedLength[1]<0)) then
        Error("Optional resolution length must be a nonnegative integer");
    fi;
    source := PerfectDualGLNZCellData(n,data);
    one := IdentityMat(n); top := source.cellDimension;
    glcells := source.cells; tangents := source.tangents;
    glElts := source.elts; eltIndex := source.elementIndex;
    orientation := source.orientation; transport := source.transport;
    K := source.subgroup;
    # Match HAP's ContractibleGcomplex convention (including SL3Zs).
    recordedLength := Maximum(1000,top);
    if Length(requestedLength)=1 then
        recordedLength := Maximum(top,requestedLength[1]);
    fi;
    GL := Objectify(HapNonFreeResolution,rec(
        group := source.group, elts := glElts, dimension := source.dimension,
        boundary := source.boundary, stabilizer := source.stabilizer,
        action := source.action, homotopy := fail,
        properties := [["length",recordedLength],["characteristic",0],["type","resolution"]]
    ));
    if not IsBoundGlobal("RestrictNonFreeResolution") then
        Read(Filename(DirectoryHome(), "bruhattits/restrict_nonfree.g"));
    fi;
    restrictResolution := ValueGlobal("RestrictNonFreeResolution");
    R := restrictResolution(GL,K);
    restrictedStabilizer := R!.stabilizer;
    R!.stabilizer := function(d,k)
        local H;
        H := restrictedStabilizer(d,k); SetIsFinite(H,true); return H;
    end;

    # HAP's FreeGResolution also asks for action(d,k,g) when g does NOT
    # stabilize the representative. Extend its orientation character using
    # the same right-coset convention as HAP's ExtendScalars:
    # r represents H*g^-1, so r*g lies in H. Normalize the representative
    # of H itself to ensure the extension agrees with the character on H.
    # Do this AFTER restriction: these must be cosets of the SL stabilizer.
    stabilizerAction := R!.action;
    actionCache := List([0..top],d -> []);
    R!.action := function(d,k,j)
        local i, H, g, r, identityRepresentative, h;
        i := AbsInt(k);
        if not IsBound(actionCache[d+1][i]) then actionCache[d+1][i] := []; fi;
        if not IsBound(actionCache[d+1][i][j]) then
            H := R!.stabilizer(d,i);
            g := R!.elts[j];
            identityRepresentative := CanonicalRightCountableCosetElement(H,one);
            r := CanonicalRightCountableCosetElement(H,g^-1);
            h := identityRepresentative^-1*r*g;
            actionCache[d+1][i][j] := stabilizerAction(d,i,eltIndex(R!.elts,h));
        fi;
        return actionCache[d+1][i][j];
    end;

    # Intern actual oriented cells, identifying stabilizer-equivalent words.
    # This is essential: plain cancellation of [cell,group-index] pairs does
    # not implement the relations in a nonfree permutation module.
    cells := List([0..top],d -> []);
    dictionaries := List([0..top],d -> NewDictionary([],true));
    registrations := List([0..top],d -> NewDictionary([],true));
    representatives := [];
    register := function(d,term)
        local original, i, g, EXT, key, pos, B, sign, cached;
        cached := LookupDictionary(registrations[d+1],[AbsInt(term[1]),term[2]]);
        if cached<>fail then return [cached[1],SignInt(term[1])*cached[2]]; fi;
        original := R!.toOriginal(d,[term])[1];
        i := AbsInt(original[1]); g := glElts[original[2]];
        EXT := glcells[d+1][i]*g^-1;
        key := [i,Set(Concatenation(EXT,-EXT))]; MakeImmutable(key);
        pos := LookupDictionary(dictionaries[d+1],key);
        B := transport(tangents[d+1][i],g);
        if pos=fail then
            pos := Length(cells[d+1])+1;
            Add(cells[d+1],rec(word := [AbsInt(term[1]),term[2]],basis := B));
            AddDictionary(dictionaries[d+1],key,pos);
            sign := 1;
        else
            sign := orientation(B,cells[d+1][pos].basis);
        fi;
        AddDictionary(registrations[d+1],[AbsInt(term[1]),term[2]],[pos,sign]);
        return [pos,SignInt(term[1])*sign];
    end;
    normal := function(d,word)
        local values, term, p;
        values := [];
        for term in word do
            p := register(d,term);
            if not IsBound(values[p[1]]) then values[p[1]] := 0; fi;
            values[p[1]] := values[p[1]]+p[2];
        od;
        return List(Filtered([1..Length(values)],
            i -> IsBound(values[i]) and values[i]<>0),i -> [i,values[i]]);
    end;
    expand := function(d,sparse)
        local word, p, i, t;
        word := [];
        for p in sparse do
            t := cells[d+1][p[1]].word;
            for i in [1..AbsInt(p[2])] do
                Add(word,[SignInt(p[2])*t[1],t[2]]);
            od;
        od;
        return word;
    end;
    differential := function(d,word)
        local result, term, b, g;
        if d=0 then return []; fi;
        result := [];
        for term in word do
            g := R!.elts[term[2]];
            for b in R!.boundary(d,term[1]) do
                Add(result,[b[1],eltIndex(R!.elts,g*R!.elts[b[2]])]);
            od;
        od;
        return expand(d-1,normal(d-1,result));
    end;
    # HAP convention: no contracting homotopy is supplied.
    R!.homotopy := fail;
    R!.normalForm := function(d,word) return normal(d,word); end;
    R!.chainBoundary := differential;
    R!.cellRepresentatives := function(d)
        local k;
        k := R!.dimension(d);
        if k=0 then return []; fi;
        if not IsBound(representatives[d+1]) then
            representatives[d+1] := List(R!.restrictionCells[d+1],c ->
                glcells[d+1][c.originalCell]*c.translate^-1);
        fi;
        return representatives[d+1];
    end;
    if IsBound(data.directory) then R!.perfcompDirectory := data.directory; fi;
    R!.perfcompDescription := data.description;
    R!.cellDimension := top;
    return R;
end;

# HAP caps FreeGResolution(P,N) at Length(P). A finite-dimensional exact
# cellular complex continues by zero modules, while its finite stabilizers
# can contribute free-resolution generators in arbitrarily high degrees.
PerfectDualFreeResolution := function(R,N)
    local P, properties;
    if not IsHapNonFreeResolution(R) or not IsBound(R!.perfcompDescription) then
        Error("Expected a PerfectDualSLNZ or PerfectDualSLNZWrappers object");
    fi;
    if not IsInt(N) or N<1 then Error("N must be a positive integer"); fi;
    properties := StructuralCopy(R!.properties);
    First(properties,p -> p[1]="length")[2] := Maximum(Length(R),N);
    P := Objectify(HapNonFreeResolution,rec(
        group := R!.group, elts := R!.elts, dimension := R!.dimension,
        boundary := R!.boundary, stabilizer := R!.stabilizer,
        action := R!.action, homotopy := fail, properties := properties
    ));
    return FreeGResolution(P,N);
end;
