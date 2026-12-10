(* Short checks behind numbers added to the report on 10 Dec, outside model.nb.
   Run: wolframscript -file extra/report_checks.wl *)

(* 1. Period doubling of the exact model: impact acceleration -2(1+e^2)/(1+e)^2 g,
      combined with the fixed point gamma cos(phi) = 2 pi (1-e). *)
gpdMap[e_] := Sqrt[4 (1 + e)^2 + (2 Pi (1 - e))^2];
gpdExact[e_] := Sqrt[(2 Pi (1 - e))^2 + (4 (1 + e^2)/(1 + e))^2];
Print["e, gamma_pd high-bounce, gamma_pd exact"];
Scan[Print[{#, N[gpdMap[#], 4], N[gpdExact[#], 4]}] &, {0.3, 0.5, 0.8, 0.95}];

(* Exact impact step (same equations as model.nb Section 4), first contact by
   stepping forward then bisection. *)
step[{phi_, U_}, G_, e_] := Module[{gap, p = phi + 10^-6, h = 10^-3, q, a, b, m},
  gap[x_] := G Sin[phi] + U (x - phi) - (x - phi)^2/2 - G Sin[x];
  While[gap[p] gap[p + h] > 0, p += h];
  {a, b} = {p, p + h};
  Do[m = (a + b)/2; If[gap[a] gap[m] <= 0, b = m, a = m], {60}];
  m = (a + b)/2;
  {m, (1 + e) G Cos[m] - e (U - (m - phi))}];

jac[x_, G_, e_, h_ : 10^-6] := Transpose@Table[
   (step[x + h d, G, e] - step[x - h d, G, e])/(2 h), {d, {{1, 0}, {0, 1}}}];

(* 2. Fixed points with one bounce every n paddle cycles at gamma = 4.2, e = 0.8 *)
With[{e = 0.8, g = 4.2},
 Module[{G = g/(2 (1 + e)), phi, x},
  Print["n, impact acceleration / g, |multipliers| (exact model)"];
  Do[
   phi = ArcCos[2 Pi n (1 - e)/g];
   x = {phi, Pi n};
   Print[{n, N[-G Sin[phi], 3], Abs[Eigenvalues[jac[x, G, e]]] // N}],
   {n, 1, 3}]]];

(* 3. Mean bounces before a drop with no feedback (K = 0):
      delta_{k+1} = e delta_k + xi_k, xi ~ N(0,1), drop when |delta| > pi *)
SeedRandom[1];
drop[] := Module[{d = 0., k = 0}, While[Abs[d] <= Pi, d = 0.8 d + RandomVariate[NormalDistribution[]]; k++]; k];
Print["mean bounces before a drop, K = 0: ", N@Mean@Table[drop[], {50000}]];
