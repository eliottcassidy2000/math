# Rule 126: equal triple totals cannot preserve the column

The [crossing-triple recurrence](https://github.com/eliottcassidy2000/abstract-structures/blob/a3514941ba2c74f32781e085cd3f3090224e46bc/abstract-concepts/rule126-cross-reset-triples-total-recurrence.md) equates the total across a reset with the total of ordered panel progressions at half the width. The [founding atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md) distinguishes an equality of totals from an equivalence respecting a named mark. Here the marks provably differ in a positive fraction of any bijection, although the first quarter agrees exactly.

Let h=2^k, k≥4, H=h/4. Use the half-width column mark s, 0≤s<h (the physical crossing column is h+s). Write OK(x,d) for 0≤d≤x and d & floor((x−d)/2)=0, and S_x for the set of such d. Let B(s) be the count of ordered progressions (e,u,y) in S_s, including equal endpoints, with e+y=2u. The seam formula gives A_h(s) by requiring u∈S_s, 0≤e<h−s, y=2u−e and OK(h+s,e), OK(h+s,y).

The exact first band is

    A_h(s)−B(s) = 0                     for 0≤s<H,
    A_h(H+v)−B(H+v) = 2 B(v)            for 0≤v<H/4,
    A_h(H+H/4)−B(H+H/4) = 2 B(H/4)+4.

## Proof

On the stated range any ordinary panel progression automatically satisfies the earlier light-cone cutoff e+s<h, and adding h/2 to each mask argument does not affect the mask on a low offset. Conversely, if a seam endpoint d is below 2H, its mask at h+s agrees in the lower bits with d & floor((s−d)/2). If d>s, this floor is −b where b=ceil((d−s)/2). A zero AND would require d to be a submask of b−1, impossible since b−1<d. Thus a seam triple not from the ordinary panel must have an endpoint at least 2H. This proves the first band since 2u≤2s<2H there.

For s=H+v, 0≤v≤H/4, there is at most one such endpoint. Write it as 2H+w, the other as a, and the midpoint as H+z. The equation is w+a=2z. The middle condition is exactly z∈S_v, since z≤v and floor((v−z)/2) cannot meet the H-bit. Both endpoint orders satisfy the earlier cutoff: even the large endpoint is ≤2H+2v and adding s gives at most 3H+3v<4H.

For w,a<H/2 the two endpoint masks reduce exactly to membership in S_v. Indeed the lower bit arguments are obtained from floor((v−w)/2) or floor((v−a)/2) by adding 3H/2 or 5H/2, respectively, which are multiples of H/2. The 2H bit of the large endpoint does not meet its mask (whose second argument is <2H). The same negative-mask argument handles w or a above v. These are precisely B(v) ordered triples (w,z,a), with two choices for which physical endpoint is high. At v=H/4 only, z=v can give (w,a)=(H/2,0) or (0,H/2). Both pass directly, giving four extra seam triples. This proves the formula.

## Bijection obstruction

Through s=5h/16−1, the net surplus is 2 times the whole panel total at width h/16. Any bijection to the ordered panel triples must move at least that many across this particular marked column cut. Using the recurrence in the source, the fraction of all seam triples that must cross this cut has a lower bound tending to 2/ρ^4, about 1.24%, with ρ=(3+√17)/2. The first mismatch is already at s=h/4, with exactly two extras. This does not rule out a bijection that changes the column, or a correspondence in the stabilized regime.

Direct mask replay through h=512 checked all 321 columns in the stated bands:

```js
const ok=(x,d)=>d>=0&&d<=x&&!(d&((x-d)>>1));
let checks=0;for(let h=16;h<=512;h*=2){
const a=(h,s)=>{let A=0,B=0;for(let u=0;u<=s;u++)if(ok(s,u)){
for(let e=0;e<h-s;e++)A+=+(ok(h+s,e)&&ok(h+s,2*u-e));
for(let e=0;e<=s;e++)B+=+(ok(s,e)&&ok(s,2*u-e));}return [A,B]};
const H=h/4;
for(let s=0;s<=H+H/4;s++){let [A,B]=a(h,s),expected=0;
if(s>=H){expected=2*a(h,s-H)[1]+(s===H+H/4?4:0);}
if(A-B!==expected)throw Error([h,s,A,B,expected]);checks++;}
}console.log(checks);
```

This is only for the public singleton Rule 126 orbit. It does not settle a Rule 30 prize or Gilbreath's conjecture.
