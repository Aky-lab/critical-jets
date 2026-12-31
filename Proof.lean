-- One normal coordinate, with the tangential linear term encoded by t.
def model (P B b t v p : Rat) := -P*v*v + 2*t*v + 2*(b+B*v)*p + p*p
theorem saddle (P B b t z p S r : Rat)
    (hp : b+B*z+p=0) (hz : -P*z+t+B*p=0) :
    model P B b t (z+r) (p+S*r) - model P B b t z p =
    (S*S + 2*S*B - P)*r*r := by
  unfold model
  grind

theorem maximal (Q B P R S : Rat) (q : 0 < Q) (stable : 0 ≤ Q*R+B)
    (eq : Q*R*R+2*B*R=P) (ineq : Q*S*S+2*B*S≤P) : S ≤ R := by
  apply Classical.byContradiction; intro h
  have pos : 0 < S-R := by grind
  have aux := Rat.mul_pos q pos
  have g : 0 < Q*(S-R)+2*(Q*R+B) := by grind
  have gg := Rat.mul_pos pos g
  grind

theorem stationary_trace (Q B P R A u c : Rat) (eq : Q*R*R+2*B*R=P)
    (lyap : (Q*R+B+u)*c=A) :
    (Q*P+(Q*R+u)^2)*c=2*Q*A*R+u^2*c := by grind


