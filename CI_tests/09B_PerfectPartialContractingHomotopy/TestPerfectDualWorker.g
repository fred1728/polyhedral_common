# Exercise the shared worker independently of HAP.
OnBreak := function() ForceQuitGap(1); end;
Read("perfect_dual_cycle_lift.g");

TestPerfectDualWorker := function(rank)
    local desc, C, data, x, y, edge, process;
    desc := GenerateTspaceDescription_classic(rank,true);
    C := PerfectDualCycleLift(desc);
    data := C.complex();
    process := PerfectDualWorkers[rank].process;
    x := data.cells[2][1].boundary;
    edge := rec(iOrb := 1, M := IdentityMat(rank), value := -1);
    y := PERFCOMP_dual_chain_contracting_homotopy(desc,0,x);
    if C.boundary(1,Concatenation(y,[edge]))<>[] then Error("Incorrect lift"); fi;
    if PERFCOMP_dual_chain_boundary(desc,0,Concatenation(
        List([1..500],i -> x)))<>0 then Error("Incorrect large request"); fi;
    if not IsIdenticalObj(process,PerfectDualWorkers[rank].process) then
        Error("A second worker was started");
    fi;
    data.cells[1] := [];
    if IsEmpty(C.complex().cells[1]) then Error("Caller changed cached data"); fi;
    C.close();
    if not IsClosedStream(process) or C.boundary(0,x)<>0 then
        Error("Worker failed to close or restart");
    fi;
    C.close();
    Print("Passed dual worker checks for rank ",rank,"\n");
end;
Perform([2,3,4],TestPerfectDualWorker);
QUIT;
