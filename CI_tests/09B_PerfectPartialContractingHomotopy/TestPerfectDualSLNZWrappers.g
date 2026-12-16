# Reuse the structural checks with the public-wrapper constructor.
OnBreak := function() ForceQuitGap(1); end;
Read("perfect_dual_slnz_wrappers.g");
PerfectDualTestConstructor := PerfectDualSLNZWrappers;
Read("TestPerfectDualSLNZ.g");
