structure Tests = struct open Harness structure I = IterSolve

(* 3x3 SPD system:
   A = [[4,1,0],[1,3,1],[0,1,2]], b = [1,2,3]
   Solution (from Gaussian elimination): approx [0.0435, 0.3043, 1.3478] *)
val coo3 = { rows = 3, cols = 3
           , entries = [ (0,0,4.0),(0,1,1.0)
                       , (1,0,1.0),(1,1,3.0),(1,2,1.0)
                       , (2,1,1.0),(2,2,2.0) ] }

(* 2x2 SPD system: A = [[4,1],[1,3]], b = [1,2]
   Solution: x = [1/11, 7/11] *)
val coo2 = { rows = 2, cols = 2
           , entries = [(0,0,4.0),(0,1,1.0),(1,0,1.0),(1,1,3.0)] }

fun run () = let
  val () = section "CG vs dense on 2x2 SPD"
  val A2  = Sparse.fromCoo coo2
  val b2  = [1.0, 2.0]
  val (xCG2, xD2) = I.compareDense A2 b2
  val () = checkRealTol 1E~3 "x[0] CG vs dense" (List.nth (xD2, 0), List.nth (xCG2, 0))
  val () = checkRealTol 1E~3 "x[1] CG vs dense" (List.nth (xD2, 1), List.nth (xCG2, 1))
  (* Known exact values *)
  val () = checkRealTol 1E~3 "x[0] exact" (1.0/11.0, List.nth (xCG2, 0))

  val () = section "CG vs dense on 3x3 SPD"
  val A3  = Sparse.fromCoo coo3
  val b3  = [1.0, 2.0, 3.0]
  val (xCG3, xD3) = I.compareDense A3 b3
  (* CG should match dense within 1e-3 *)
  val () = checkRealTol 1E~3 "x3[0] CG vs dense" (List.nth (xD3, 0), List.nth (xCG3, 0))
  val () = checkRealTol 1E~3 "x3[1] CG vs dense" (List.nth (xD3, 1), List.nth (xCG3, 1))
  val () = checkRealTol 1E~3 "x3[2] CG vs dense" (List.nth (xD3, 2), List.nth (xCG3, 2))

  val () = section "CG breakdown"
  fun diag (a, b) = Sparse.fromCoo { rows = 2, cols = 2, entries = [(0,0,a),(1,1,b)] }
  val zero2 = [0.0, 0.0]
  fun broke f = (ignore (f ()); ~1) handle I.Breakdown { iteration, ... } => iteration
  fun near tol (xs, ys) =
    List.length xs = List.length ys andalso
    ListPair.all (fn (x, y) => Real.abs (x - y) <= tol) (xs, ys)
  val () = checkInt "p^T A p = 0 raises at step 0"
             (0, broke (fn () => I.cg (diag (1.0, ~1.0)) [1.0, 1.0] zero2 1000))
  val () = checkInt "zero matrix raises at step 0"
             (0, broke (fn () => I.cg (diag (0.0, 0.0)) [1.0, 1.0] zero2 1000))
  val () = checkInt "infinite rhs raises at step 0"
             (0, broke (fn () => I.cg A2 [Real.posInf, 1.0] zero2 1000))
  val () = check "maxIt = 0 never steps"
             (near 0.0 (zero2, I.cg (diag (1.0, ~1.0)) [1.0, 1.0] zero2 0))
  val () = check "negative definite still solved"
             (near 1E~9 ([~1.0, ~0.5], I.cg (diag (~1.0, ~2.0)) [1.0, 1.0] zero2 1000))

  val () = section "CG stopping rule scales with b"
  val () = check "rhs of norm 2e-11"
             (near 1E~20 ([1E~11 / 11.0, 7E~11 / 11.0], I.cg A2 [1E~11, 2E~11] zero2 1000))
  val () = check "rhs of norm 2e-100"
             (near 1E~109 ([1E~100 / 11.0, 7E~100 / 11.0], I.cg A2 [1E~100, 2E~100] zero2 1000))
  val () = check "large rhs"
             (near 1E~1 ([1E10 / 11.0, 7E10 / 11.0], I.cg A2 [1E10, 2E10] zero2 1000))
  val () = check "zero rhs gives exactly zero"
             (near 0.0 (zero2, I.cg A2 zero2 [5.0, 6.0] 1000))
  val () = check "zero rhs, maxIt = 0 gives x0"
             (near 0.0 ([5.0, 6.0], I.cg A2 zero2 [5.0, 6.0] 0))

  val () = section "CG dimension checks"
  fun dim f = (ignore (f ()); false) handle Matrix.Dim m => String.isPrefix "cg: " m
  val () = check "rhs too long" (dim (fn () => I.cg A2 [1.0, 2.0, 99.0] zero2 1000))
  val () = check "rhs too short" (dim (fn () => I.cg A2 [1.0] zero2 1000))
  val () = check "x0 wrong length" (dim (fn () => I.cg A2 b2 [0.0] 1000))
  val wide = Sparse.fromCoo { rows = 2, cols = 3, entries = [(0,0,1.0),(1,1,1.0)] }
  val () = check "matrix not square" (dim (fn () => I.cg wide b2 [0.0, 0.0, 0.0] 1000))

  val () = section "compareDense sums duplicate entries"
  val dup1 = Sparse.fromCoo { rows = 1, cols = 1, entries = [(0,0,2.0),(0,0,2.0)] }
  val (dc1, dd1) = I.compareDense dup1 [4.0]
  val () = check "1x1 CG" (near 1E~9 ([1.0], dc1))
  val () = check "1x1 dense" (near 1E~9 ([1.0], dd1))
  val dup2 = Sparse.fromCoo { rows = 2, cols = 2
                            , entries = [ (0,0,1.0),(0,1,1.0),(1,0,0.5)
                                        , (1,1,3.0),(0,0,3.0),(1,0,0.5) ] }
  val (_, dd2) = I.compareDense dup2 b2
  val () = check "2x2 dense" (near 1E~9 ([1.0/11.0, 7.0/11.0], dd2))
in Harness.run () end end
