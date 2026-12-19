# The completed Rule 30 cut telescope needs only boundary bits

The [moving-cut Fibonacci formula](https://github.com/eliottcassidy2000/math/blob/a47b23aa7e64b665b48b1f2cf064a0f6c3231a40/research/rule30-moving-center-cuts-fibonacci-residue-kernel.md) leaves a mod-three census of actual nonlinear forcing cells in the completed region. That census has an exact **boundary-only** expression in unforced row bits. For a shift interval [l,u] with length L=u−l≤M−3, the completed region in either chosen interior wing may have quadratic area in L, but its parity needs at most 24(L+2) marked row-bit reads in total. No nonlinear forcing values strictly inside that region are needed. The *incomplete* cut cells remain a separate term.

## Geometry before cancellation

For each time s, let W_s(i) be the indicator of a completed source cell multiplied by the mod-three weight 1_{M−|i| not divisible by 3}. Keep only depths exceeding chosen wing exclusions W_- and W_+ (allow −1 to keep a wing intact). Exactly as in the Fibonacci formula, set K=M−1−|i|. The test is

    K≥0,  s−|i|>W_sign(i),  s−M−K≥l,  s−M−(K mod 2)≤u.

For M+l≤s≤M+u, the magnitude |i| on either half has just the interval

    A_s=2M+l−s−1 ≤ |i| ≤ min(M−1,s−W_sign(i)−1)=B_s.

Here A_s≥2 and both ends move by at most one per row, with the interval widening. At s=M+u+1 one additionally needs K odd. Later rows vanish. Earlier than M+l there is no support because |i|≤M−1. The last row is only a single parity-restricted strip of length at most L+2 on either half.

## Move the forcing back onto the boundary

Over F₂, v_s=u_(s+1)+L90 u_s. The two shifts of L90 are adjoint to one another. Hence with the singleton orbit, or with any orbit obeying the same forced Rule 90 relation,

    XOR_(s,i) W_s(i) v_s(i)
      = XOR_(s,i) [ W_(s−1)(i)+W_s(i−1)+W_s(i+1) ] u_s(i).

The weight w(i)=1_{M−|i| not divisible by 3}, restricted to a single half-line, satisfies w(i−1)+w(i+1)=w(i) away from its origin, because each complete residue triple has two ones. Thus the bracket vanishes wherever i and its two neighbors are away from the moving spatial boundaries and both time slices meet the same mark. In the main time strip, at most four sites per half can survive: the two sites at each endpoint. If the interval is empty there is no contribution there; the same outer-endpoint argument applies when it first becomes nonempty. The kink at the origin does not enter because A_s≥2 there. There are at most L+1 main rows, followed by two terminal rows carrying at most a constant multiple of L+2 sites from the last two masks. This gives the stated conservative bound of 24(L+2) row bits. The formula states which bits including boundary cancellations, so that bound needs no separate rank assumption.

For period-aligned comparisons, use this on each slab's complete region and keep the remaining inverted-Lucas terms exactly as before. A useful next test for a nonzero witness is to use cuts with equal incomplete terms but distinct boundary reads. No equality of the incomplete terms is asserted here.

## Direct replay

```js

const O=256n,R=[1n<<O];
for(let t=0;t<128;t++) R.push((R[t]<<1n)^(R[t]|(R[t]>>1n)));
const L=x=>(x<<1n)^(x>>1n);
function weight(M,l,u,Wm,Wp,s){
 let z=0n;
 for(let i=1-M;i<M;i++){
  const a=Math.abs(i),K=M-1-a,W=i<0?Wm:Wp;
  if(s-a<=W||s-M-K<l||s-M-(K&1)>u||(K+1)%3===0)continue;
  z|=1n<<(O+BigInt(i));
 }
 return z;
}
const pop=n=>n.toString(2).replace(/0/g,"").length;
for(const M of [8,16,32,64])for(let l=1-M;l<0;l+=3)for(let u=l;u<0;u+=5){
 if(u-l>M-3)continue;
 for(const [wm,wp] of [[-1,-1],[0,3],[7,2],[12,12]]){
  let a=0,b=0,n=0;
  for(let s=M+l;s<=M+u+2;s++){
   const T=weight(M,l,u,wm,wp,s),D=weight(M,l,u,wm,wp,s-1)^L(T);
   a^=pop((R[s]&~(R[s]>>1n))&T)&1;
   b^=pop(R[s]&D)&1;n+=pop(D);
   if(s<=M+u && pop(D)>8)throw Error("core width");
  }
  if(a!==b || n>24*(u-l+2))throw Error([M,l,u,wm,wp,a,b,n]);
 }
}

```

Archive transfers: [dissection boundary sums](https://github.com/eliottcassidy2000/math/blob/c2ce0d59e63dbc1f5dc16960154522464d8b441f/05-knowledge/results/session71_dissection_norm_alignment_20261026/session71-norm-audit/REPORT.md) identify what a boundary preserves; [retimed Gilbreath guards](https://github.com/eliottcassidy2000/math/blob/11c9a2a6922985d9c5ca035abc301aa6203f8e1c/research/gilbreath-quartic-guard-placement-retiming-and-eleven-waiver-profile.md) preserve physical intervals across a chosen guard motion; [unequal tournament seams](https://github.com/eliottcassidy2000/math/blob/51756038056b69ff9fe603df4976a88d392824a8/05-knowledge/results/tournament_unequal_triangle_seam_first_visible_motif_seven_20261211.md) separate the two marked shores. The transfer is an exact adjoint identity, not a proof of a Rule 30 prize or a consequence for prime gaps.

## The same reads recover the entire completed cut polynomial

The boundary reduction is coefficientwise, not just a mod-three accident. On complete cells replace the scalar weight by the Laurent polynomial

    W_s(i;z)=z^(s−M−K) P_K(z²),    K=M−1−|i|,

and keep zero elsewhere, where P_K is the Fibonacci polynomial from the moving-cut result. Its coefficient of z^δ gives that cell's contribution to the particular shift δ. Inside a half-line the neighbors have indices K−1,K+1; the previous time contributes z⁻¹ times the same polynomial. The Fibonacci recurrence gives the exact equality

    z² P_(K−1)(z²)+P_(K+1)(z²)=P_K(z²),

so W_(s−1)(i;z)+W_s(i−1;z)+W_s(i+1;z)=0 off the same geometric boundary. The same linear number of physical row bits therefore recovers the completed part **at every shift simultaneously**, not just its XOR or its projection modulo a period. Specializing z=1 or reducing modulo z^q−1 can be done afterward. This does not recover the incomplete source cells.
