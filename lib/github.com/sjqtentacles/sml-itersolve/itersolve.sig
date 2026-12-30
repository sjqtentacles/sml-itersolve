signature ITERSOLVE =
sig
  (* Raised by cg when a step cannot be computed: p^T A p is zero or not finite,
     which happens for some indefinite or singular matrices and for NaN or
     infinite input. iteration counts the steps completed before it. *)
  exception Breakdown of { iteration : int, pAp : real }

  (* cg A b x0 maxIt. Raises Matrix.Dim unless A is square and b and x0 both
     have its dimension. *)
  val cg : Sparse.csr -> real list -> real list -> int -> real list
  val compareDense : Sparse.csr -> real list -> real list * real list
end
