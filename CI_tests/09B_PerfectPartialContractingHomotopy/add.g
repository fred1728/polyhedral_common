# Run from CI_tests/09B_PerfectContractingHomotopy.
if not IsBound(PERFCOMP_chain_simplification) then
    CallFuncList(function()
        local saved;
        saved := OnBreak;
        Read("../common.g");
        OnBreak := saved;
        Read("../access_points.g");
    end, []);
fi;

ChainNegate := function(chain)
    return List(chain, function(term)
        local negative;
        negative := ShallowCopy(term);
        negative.value := -term.value;
        return negative;
    end);
end;

# GAP negates lists elementwise. Supply the inverse for PERFCOMP terms.
InstallOtherMethod(AdditiveInverseSameMutability, "for a PERFCOMP chain term",
    [IsRecord], function(term)
        local inverse;
        if not (IsBound(term.iOrb) and IsPosInt(term.iOrb) and
                IsBound(term.M) and IsMatrix(term.M) and
                IsBound(term.value) and IsRat(term.value)) then
            TryNextMethod();
        fi;
        inverse := ChainNegate([term])[1];
        if not IsMutable(term) then MakeImmutable(inverse); fi;
        return inverse;
    end);

# The orbit numbers in both chains refer to the same PERFCOMP level d.
# For the dual complex, d is the cell dimension.
ChainAdd := function(desc,d,a,b)
    if IsEmpty(a) and IsEmpty(b) then return []; fi;
    return PERFCOMP_chain_simplification(desc,d,Concatenation(a,b));
end;
