(* Extra report figures: phase portrait of the impact map and time series of ball and plate.
   Usage: wolframscript -file report_figs.wl <figure folder> *)
out = $ScriptCommandLine[[2]];
e = 0.8; n = 1;
ink = RGBColor["#2B2724"]; acc = RGBColor["#C2553A"]; grey = GrayLevel[0.72]; blue = RGBColor["#6F8FAF"];
sty = {FrameStyle -> Directive[ink, 14], LabelStyle -> Directive[ink, 15, FontFamily -> "Arial"]};
map[{phi_, v_}, gam_] := With[{p = phi + v}, {Mod[p, 2 Pi], e v + gam Cos[p]}];
fixedPoint[gam_] := {ArcCos[2 Pi n (1 - e)/gam], 2 Pi n};
orbit[gam_, x0_, ntr_, nk_] := NestList[map[#, gam] &, Nest[map[#, gam] &, x0, ntr], nk - 1];

exactStepK = Compile[{{phik, _Real}, {U, _Real}, {G, _Real}, {ee, _Real}, {c, _Real}},
  Module[{w, d, h, gnew, lo, hi, mid, gm, phin, Un, ap, found = False, it = 0, ph = phik, uu = U, stuck = 0.},
   w = uu - G Cos[ph];
   If[w < 10.^-7 && G <= 1., Return[{ph + 2. Pi, G Cos[ph], 2.}]];
   If[w < 10.^-7 && -G Sin[ph] > -1., ph = ph + Mod[ArcSin[1./G] - ph, 2. Pi]; uu = G Cos[ph]; w = 0.; stuck = 1.];
   ap = -G Sin[ph]; h = If[w > 0., Min[0.02, 0.2 w/Max[1. + ap, 0.1]], 0.02]; d = h;
   While[! found && it < 200000, gnew = G Sin[ph] + uu d - d^2/2. - G Sin[ph + d]; If[gnew < 0., found = True, d = d + h; it++]];
   lo = d - h; hi = d;
   Do[mid = (lo + hi)/2.; gm = G Sin[ph] + uu mid - mid^2/2. - G Sin[ph + mid]; If[gm > 0., lo = mid, hi = mid], {60}];
   phin = ph + (lo + hi)/2.; Un = (1. + ee) (G Cos[phin] + c) - ee (uu - (phin - ph)); {phin, Un, stuck}]];

(* Figure A: phase portraits. Map at gamma = 3.5 and 3.9; exact model at gamma = 5 *)
panel[gam_] := Show[
  ListPlot[orbit[gam, fixedPoint[gam] + {0.4, 0.4}, 0, 40], PlotStyle -> Directive[grey, PointSize[0.014]]],
  ListPlot[orbit[gam, fixedPoint[gam] + {0.01, 0.01}, 3000, 50], PlotStyle -> Directive[acc, PointSize[0.03]]],
  If[gam > 3.82, Graphics[{EdgeForm[Directive[ink, Thickness[0.003]]], White, Disk[fixedPoint[gam], {0.05, 0.13}]}], Graphics[{}]],
  PlotRange -> {{0, Pi}, {3, 10}}, Frame -> True, FrameLabel -> {"\[Phi]", "v"},
  PlotLabel -> Style[Row[{"\[Gamma] = ", gam}], ink, 16], AspectRatio -> 1, ImageSize -> 330, Evaluate[sty]];
chaosPts = Module[{G = 5./(2 (1 + e)), x = {1., 3.5}},
   Do[x = exactStepK[x[[1]], x[[2]], G, e, 0.][[1 ;; 2]], 500];
   Table[x = exactStepK[x[[1]], x[[2]], G, e, 0.][[1 ;; 2]]; {Mod[x[[1]], 2 Pi], 2 x[[2]]}, 6000]];
panelC = Show[ListPlot[chaosPts, PlotStyle -> Directive[acc, PointSize[0.004]]],
  Graphics[{EdgeForm[Directive[ink, Thickness[0.003]]], White, Disk[{ArcCos[2 Pi (1 - e)/5.], 2 Pi}, {0.1, 0.3}]}],
  PlotRange -> {{0, 2 Pi}, {-3, 13}}, Frame -> True, FrameLabel -> {"\[Phi]", "v"},
  PlotLabel -> Style["\[Gamma] = 5, exact model", ink, 16], AspectRatio -> 1, ImageSize -> 330, Evaluate[sty]];
figPhase = GraphicsRow[Append[panel /@ {3.5, 3.9}, panelC], Spacings -> 10, ImageSize -> 1000];
Export[FileNameJoin[{out, "phase_portraits.png"}], figPhase, ImageResolution -> 150];

(* Figure B: time series of ball and plate, exact model *)
series[gam_, nb_] := Module[{G = gam/(2 (1 + e)), x, r, segs = {}, t0},
  x = {ArcCos[2 Pi (1 - e)/gam], Pi};
  Do[x = exactStepK[x[[1]], x[[2]], G, e, 0.][[1 ;; 2]], 400];
  t0 = x[[1]];
  Do[r = exactStepK[x[[1]], x[[2]], G, e, 0.];
   With[{p0 = x[[1]], U = x[[2]], p1 = r[[1]]},
    AppendTo[segs, Table[{(p - t0)/(2 Pi), G Sin[p0] + U (p - p0) - (p - p0)^2/2}, {p, p0, p1, (p1 - p0)/60.}]]];
   x = r[[1 ;; 2]], nb];
  {segs, G, (x[[1]] - t0)/(2 Pi)}];
tsPanel[gam_, lab_] := Module[{segs, G, tEnd},
  {segs, G, tEnd} = series[gam, 12];
  Show[
   Plot[G Sin[2 Pi t + 0], {t, 0, 10}, PlotStyle -> Directive[grey, Thickness[0.003]]],
   ListLinePlot[segs, PlotStyle -> Directive[ink, Thickness[0.003]]],
   PlotRange -> {{0, 10}, {-2, 12}}, Frame -> True, FrameLabel -> {If[lab, "plate cycles", None], "height"},
   PlotLabel -> Style[Row[{"\[Gamma] = ", NumberForm[gam, {3, 2}]}], ink, 15], AspectRatio -> 0.22, ImageSize -> 950,
   Evaluate[sty]]];
(* plate drawn with phase origin at the first plotted impact *)
tsPanel2[gam_, lab_] := Module[{segs, G, tEnd, G2, ph0, x},
  G2 = gam/(2 (1 + e));
  x = {ArcCos[2 Pi (1 - e)/gam], Pi};
  Do[x = exactStepK[x[[1]], x[[2]], G2, e, 0.][[1 ;; 2]], 400];
  ph0 = x[[1]];
  {segs, G, tEnd} = series[gam, 12];
  Show[
   Plot[G Sin[2 Pi t + ph0], {t, 0, 10}, PlotStyle -> Directive[acc, Thickness[0.003]]],
   ListLinePlot[segs, PlotStyle -> Directive[ink, Thickness[0.003]]],
   PlotRange -> {{0, 10}, {-2.5, 12}}, Frame -> True, FrameTicks -> {{Automatic, None}, {If[lab, Automatic, Table[{k, ""}, {k, 0, 10, 2}]], None}}, FrameLabel -> {If[lab, "time (plate cycles)", None], "height"},
   PlotLabel -> Style[Row[{"\[Gamma] = ", NumberForm[gam, {3, 2}]}], ink, 15], AspectRatio -> 0.2, ImageSize -> 950,
   ImagePadding -> {{60, 10}, {If[lab, 45, 10], 25}}, Evaluate[sty]]];
figTS = Column[{tsPanel2[3.5, False], tsPanel2[3.95, False], tsPanel2[5., True]}, Spacings -> 0.5];
Export[FileNameJoin[{out, "time_series.png"}], figTS, ImageResolution -> 150];
Print["done"];
