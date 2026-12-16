# Run from CI_tests/09B_PerfectContractingHomotopy after building
# the PERF_DualPerfectComputation CMake target.
# C := PerfectDualCycleLift(GenerateTspaceDescription_classic(3,true));
# y := C.lift(d,x);  # C.boundary(d+1,y) equals x as an oriented chain.
# C.complex().cells[d+1] lists the orbit representatives in degree d.
if not IsBound(WriteChainStream) then
    CallFuncList(function()
        local saved;
        saved := OnBreak;
        Read("../common.g");
        OnBreak := saved;
        Read("../access_points.g");
    end, []);
fi;

# Share a lazy worker across resolutions and convenience calls of the same
# rank. Each GAP session owns its processes and their in-memory caches.
if not IsBound(PerfectDualWorkers) then
    PerfectDualWorkers := [];
fi;

PerfectDualCycleLift := function(desc)
    local rank, worker, close, query, lift, complex;

    if not IsInt(desc.n) or desc.n<2 or desc.nature<>"classic" or not desc.only_well_rounded then
        Error("Expected GenerateTspaceDescription_classic(n,true) for n >= 2");
    fi;
    rank := desc.n;
    if not IsBound(PerfectDualWorkers[rank]) then
        PerfectDualWorkers[rank] := rec(binary := GetBinaryFilename("PERF_DualPerfectComputation"),
            process := fail, busy := false);
    fi;
    worker := PerfectDualWorkers[rank];
    close := function()
        if worker.process<>fail then
            CloseStream(worker.process);
            worker.process := fail;
        fi;
        worker.busy := false;
        Unbind(worker.cells);
    end;

    query := function(operation,d,chain)
        local data, stream, header, line, reply, result;
        data := "";
        if operation<>"complex" then
            if not IsInt(d) or d<0 then Error("Expected a nonnegative degree"); fi;
            stream := OutputTextString(data,true);
            SetPrintFormattingStatus(stream,false);
            WriteChainStream(stream,chain);
            CloseStream(stream);
        fi;

        # Discard any partial reply left over after an interrupted call.
        if worker.busy then close(); fi;
        if worker.process=fail then
            worker.process := InputOutputLocalProcess(DirectoryCurrent(),worker.binary,
                ["--rank",String(rank),"serve"]);
            if worker.process=fail then Error("Cannot start the dual complex worker"); fi;
        fi;
        worker.busy := true;
        header := Concatenation(operation," ",String(d)," ",String(Length(data)),"\n");
        if WriteAll(worker.process,Concatenation(header,data))<>true then
            close();
            Error("Could not send the dual complex request");
        fi;
        reply := "";
        repeat
            line := ReadAll(worker.process);
            if line=fail or IsEmpty(line) then
                close();
                Error("Dual complex worker stopped during ",operation);
            fi;
            Append(reply,line);
        until EndsWith(reply,";\n");
        worker.busy := false;
        if reply="invalid;\n" then
            Error("Invalid dual chain input. Check the degree, orbit numbers, ",
                "rational coefficients, and unimodular ",rank,"-by-",rank," matrices.");
        fi;
        stream := InputTextString(reply);
        result := ReadAsFunction(stream)();
        CloseStream(stream);
        return result;
    end;

    lift := function(d,chain)
        local result;
        result := query("lift",d,chain);
        if result=fail then Error("Expected a cycle in the augmented dual complex"); fi;
        return result;
    end;

    complex := function()
        if not IsBound(worker.cells) then
            worker.cells := query("complex",0,[]);
        fi;
        # Preserve the original interface: callers can edit their own copy.
        return StructuralCopy(worker.cells);
    end;

    return rec(
        boundary := function(d,chain) return query("boundary",d,chain); end,
        lift := lift,
        close := close,
        complex := complex);
end;

PERFCOMP_dual_chain_boundary := function(desc,d,chain)
    return PerfectDualCycleLift(desc).boundary(d,chain);
end;

PERFCOMP_dual_chain_contracting_homotopy := function(desc,d,chain)
    return PerfectDualCycleLift(desc).lift(d,chain);
end;
