# Shared cached and batched PERFCOMP provider for construction and export.
if not IsBound(PerfectDualGLNZCellData) then
    Read("perfect_dual_slnz_common.g");
fi;

PerfectDualSLNZCachedData := function(n)
    local desc, tmp, binary, cache, run, levels, loadLevel;
    if not IsInt(n) or n<2 then Error("n must be an integer >= 2"); fi;
    desc := GenerateTspaceDescription_classic(n,true);
    tmp := DirectoryTemporary();
    binary := GetBinaryFilename("PERF_SerialPerfectComputation");
    cache := Filename(tmp,"enumeration.cache");
    # One private cache per object; primal incidences are needed by the upper-face query.
    # Each batch is a single backend process. Keep the log on failure.
    run := function(queries, input)
        local namelist, log, output, name, status, result, readOutput;
        namelist := Filename(tmp,"query.nml"); log := Filename(tmp,"query.log");
        if input<>fail then
            RemoveFileIfExist(Filename(tmp,"faces"));
            WriteListMatrixFile(Filename(tmp,"faces"),input);
        fi;
        output := OutputTextFile(namelist,false);
        AppendTo(output,"&DATA\n arithmetic = \"gmp\"\n OnlyWellRounded = T\n",
            " ComputeBoundary = T\n ComputeContractingHomotopy = F\n",
            " CacheFile = \"",cache,"\"\n/\n");
        write_t_space(output,desc);
        AppendTo(output,"&QUERIES\n");
        for name in RecNames(queries) do
            if IsInt(queries.(name)) then
                AppendTo(output," ",name," = ",queries.(name),"\n");
            else
                RemoveFileIfExist(Filename(tmp,queries.(name)));
                AppendTo(output," ",name," = \"",Filename(tmp,queries.(name)),"\"\n");
            fi;
        od;
        if input<>fail then
            RemoveFileIfExist(Filename(tmp,"faces.output"));
            AppendTo(output," FileStabilizerQueries = \"",Filename(tmp,"faces"),"\"\n");
        fi;
        AppendTo(output,"/\n"); CloseStream(output);
        output := OutputTextFile(log,false);
        Info(InfoPerfectDualSLNZ,1,"PERFCOMP query ",RecNames(queries));
        status := Process(DirectoryCurrent(),"/bin/sh",InputTextNone(),output,
            ["-c","\"$1\" \"$2\" 2>&1; status=$?; exit \"$status\"",
             "perfcomp",binary,namelist]);
        CloseStream(output);
        if status<>0 then
            Error("PERFCOMP failed (status ",status,"); inspect ",log,
                "; enumeration cache retained at ",cache);
        fi;
        readOutput := function(filename)
            local path, stream, firstLine;
            path := Filename(tmp,filename);
            if not IsExistingFile(path) then
                Error("Missing PERFCOMP output: ",path,"; inspect ",log);
            fi;
            stream := InputTextFile(path);
            firstLine := ReadLine(stream);
            CloseStream(stream);
            if firstLine=fail then
                Error("Empty PERFCOMP output: ",path,"; inspect ",log,
                    " and ",namelist,"; enumeration cache retained at ",cache);
            fi;
            return ReadAsFunction(path)();
        end;
        result := rec();
        for name in RecNames(queries) do
            if not IsInt(queries.(name)) then
                result.(name) := readOutput(queries.(name));
            fi;
        od;
        if input<>fail then
            result.stabilizers := readOutput("faces.output");
        fi;
        return result;
    end;
    levels := [];
    loadLevel := function(d)
        local queries;
        if not IsBound(levels[d+1]) then
            queries := rec(FileCells := "cells", IndexCell := d);
            if d>0 then
                queries.FileListUpperBoundary := "upper";
                queries.IndexUpperBoundary := d;
            fi;
            levels[d+1] := run(queries,fail);
        fi;
        return levels[d+1];
    end;
    return rec(
        description := desc,
        directory := tmp,
        counts := function()
            return run(rec(FileListNumberOrbit := "counts"),fail).FileListNumberOrbit;
        end,
        cells := d -> List(loadLevel(d).FileCells,c -> c.EXT),
        upper := d -> loadLevel(d).FileListUpperBoundary,
        stabilizers := faces -> run(rec(),faces).stabilizers
    );
end;
