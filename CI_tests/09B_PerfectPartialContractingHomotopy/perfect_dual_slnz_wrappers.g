# Like ContractibleGcomplex, record zero modules through degree 1000 by default.
# Use FreeGResolution(R,N) directly; an optional second argument overrides the length.
# Run from CI_tests/09B_PerfectContractingHomotopy:
# Read("perfect_dual_slnz_wrappers.g");
# R := PerfectDualSLNZWrappers(3);
# R!.boundary(1,1);    R!.stabilizer(1,1);
#
# This constructs the same NONFREE resolution as PerfectDualSLNZ.
# No contracting homotopy is supplied. All PERFCOMP access below uses
# the public GAP wrappers from ../access_points.g.
if not IsBound(PerfectDualSLNZFromData) then
    Read("perfect_dual_slnz_common.g");
fi;

PerfectDualSLNZWrapperData := function(n)
    local desc, numberOfOrbits, cellRepresentatives, cellStabilizers,
          dualBoundaryIncidences;
    if not IsInt(n) or n<2 then Error("n must be an integer >= 2"); fi;

    # true selects the well-rounded cells. Start with GL(n,Z) orbits;
    # the shared constructor then restricts the complex to SL(n,Z).
    desc := GenerateTspaceDescription_classic(n,true);

    numberOfOrbits := function()
        return PERFCOMP_list_number_orbit(desc);
    end;

    cellRepresentatives := function(d)
        local cells;
        # Index d is the DUAL dimension: perfect forms have d=0.
        cells := PERFCOMP_get_cells(desc,d);
        return List(cells,cell -> cell.EXT);
    end;

    cellStabilizers := function(faces)
        local stabilizers, EXT;
        stabilizers := [];
        for EXT in faces do
            Add(stabilizers,PERFCOMP_stabilizer(desc,EXT));
        od;
        return stabilizers;
    end;

    dualBoundaryIncidences := function(d)
        # A primal upper face is a dual boundary face (degree d-1).
        # Each ListMap entry gives its orbit jOrb and translating matrix M.
        # The shared constructor turns M into the left action M^-1 and
        # computes the outward-normal orientation sign of this dual facet.
        # PERFCOMP_chain_boundary instead gives the PRIMAL boundary and
        # therefore cannot be substituted here for the same resolution.
        return PERFCOMP_get_upper_cells(desc,d);
    end;

    # A plain provider record, also used by the file exporter.
    return rec(
        description := desc,
        counts := numberOfOrbits,
        cells := cellRepresentatives,
        stabilizers := cellStabilizers,
        upper := dualBoundaryIncidences
    );
end;

PerfectDualSLNZWrappers := function(n, requestedLength...)
    return CallFuncList(PerfectDualSLNZFromData,
        Concatenation([n,PerfectDualSLNZWrapperData(n)],requestedLength));
end;
