# Positive equal-area widths as an analytic centre

The [positive uniqueness lemma](https://github.com/eliottcassidy2000/math/commit/0dabc027391af371ba01495eeee50b0b845f9cd2) extends to existence and quantitative stability of the **one-axis** equations. Let a finite DAG of width contacts have terminals s,t and every vertex on a directed s-to-t path. Pin potentials x_s=0 and x_t=W>0 and set w_e=x_head−x_tail. Then the unique positive potential with conserved interior flows h_e=A/w_e (A>0) maximizes Σ_e log w_e. A topological order supplies a positive feasible point. All coordinates lie in [0,W], and approaching any vanishing width sends the objective to −∞; hence its maximum is attained inside the compact closure. Its Hessian on a pinned variation ξ is −Σ_e (dξ_e/w_e)², strictly negative for a nonzero ξ by connectedness. Its gradient equations are exactly flow conservation.

Summation by parts also determines the boundary flux H: WH=Σ w_e h_e=mA for m edges. Changing W scales every width proportionally and each flow inversely at fixed A. Solving and normalizing this one-axis model does not, by itself, prove a positive tiling of any abstract pair of contact diagrams. The paired height potentials, incidences, and nonoverlap must still be verified.

For a positive approximate pinned potential y with widths v_e, write r_i for the incoming minus outgoing divergence of A/v_e at interior vertex i. If x is the true solution, then the exact identity is
```
A Σ_e (v_e−w_e)^2/(v_e w_e) = Σ_i (x_i−y_i) r_i.
```
Indeed the divergence of A/w_e is zero, so the right side is Σ_e (w_e−v_e)(A/v_e−A/w_e). Consequently ||v−w||₂²≤(W³/A)||r||₁. For any one tile, setting B=W||r||₁/A gives v_e/w_e+w_e/v_e−2≤B; its multiplicative distortion lies between the two roots of z²−(2+B)z+1. This provides a real stability certificate based on the actual directed contacts, rather than on a finite parity read. An incompatible parity pattern cannot become positive by rescaling the aspect ratio with the directed contacts fixed.
