structure IterSolve :> ITERSOLVE =
struct
  exception Breakdown of { iteration : int, pAp : real }

  fun dot a b = ListPair.foldl (fn (x, y, s) => s + x * y) 0.0 (a, b)

  fun vecAdd a b = ListPair.map (fn (x, y) => x + y) (a, b)
  fun vecSub a b = ListPair.map (fn (x, y) => x - y) (a, b)
  fun vecScale s v = List.map (fn x => s * x) v

  (* Conjugate Gradient for SPD sparse system Ax = b.
     x0 = initial guess, maxIt = max iterations.
     Convergence: when ||r|| <= 1e-10 * min (1, ||b||) or maxIt reached. The
     ||b|| factor keeps a small right-hand side from passing as solved. *)
  fun cg (A : Sparse.csr) b x0 maxIt =
    let
      val n = #rows A
      val () =
        if #cols A <> n then raise Matrix.Dim "cg: matrix is not square"
        else if List.length b <> n then raise Matrix.Dim "cg: rhs length"
        else if List.length x0 <> n then raise Matrix.Dim "cg: initial guess length"
        else ()
      val tol = 1E~10 * Real.min (1.0, Math.sqrt (dot b b))
      fun loop x r p rsold iter =
        if iter >= maxIt orelse Math.sqrt rsold <= tol then x
        else
          let
            val ap    = Sparse.spmv A p
            val pap   = dot p ap
            val alpha = rsold / pap
            val () =
              if Real.isFinite pap andalso Real.isFinite alpha then ()
              else raise Breakdown { iteration = iter, pAp = pap }
            val x'    = vecAdd x (vecScale alpha p)
            val r'    = vecSub r (vecScale alpha ap)
            val rsnew = dot r' r'
            val beta  = rsnew / rsold
            val p'    = vecAdd r' (vecScale beta p)
          in
            loop x' r' p' rsnew (iter + 1)
          end
    in
      if maxIt > 0 andalso List.all (fn y => Real.== (y, 0.0)) b
      then List.map (fn _ => 0.0) b
      else
        let val r0 = vecSub b (Sparse.spmv A x0)
        in loop x0 r0 r0 (dot r0 r0) 0 end
    end

  (* Solve Ax = b by both CG and direct dense LU solve (via Matrix.solve).
     Returns (cg_solution, dense_solution) so they can be compared. *)
  fun compareDense (A : Sparse.csr) b =
    let
      val n  = #rows A
      val x0 = List.tabulate (n, fn _ => 0.0)
      val xCG = cg A b x0 1000

      (* Build dense matrix from COO representation; entries that repeat a
         position are summed, as Sparse.spmv does *)
      val { rows, cols, entries } = Sparse.toCoo A
      val cells = Array.array (rows * cols, 0.0)
      val () = List.app (fn (r, c, v) =>
        let val k = r * cols + c
        in Array.update (cells, k, Array.sub (cells, k) + v) end) entries
      val denseRows = List.tabulate (rows, fn r =>
        List.tabulate (cols, fn c => Array.sub (cells, r * cols + c)))
      val m = Matrix.fromRows denseRows
      val xDense = Matrix.solve m b
    in
      (xCG, xDense)
    end
end
