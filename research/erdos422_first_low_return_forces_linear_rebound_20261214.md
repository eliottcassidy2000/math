# A first late Hofstadter Q return forces a jump on the scale of its index

Use the ordinary Hofstadter Q sequence Q(1)=Q(2)=1, Q(n)=Q(n−Q(n−1))+Q(n−Q(n−2)), with all addresses legal. See [Pinn's paper](https://arxiv.org/abs/chao-dyn/9803012) for the recurrence and experimental fluctuation context. Fix h between 8 and 16, and let T be the last occurrence at most h in the checked prefix through 128. If a first later hit n with Q(n)≤h occurs, then some earlier index T<i<n−1 has
```
Q(i+1) − Q(i) ≥ ceil((n−A_h)/3).
```
In particular a first late value at most 8 needs an earlier upward jump of at least ceil((n−17)/3), not just a fixed numerical rebound. In the main branch there is also an earlier multiplicative jump by a factor R satisfying n≤K R(R+1)+S R+b_max. This forces a jump ratio on the scale of sqrt(n).

```
  h   T   K   A   S b_max
  8  14  10  17  -6   5
  9  16  13  20  -5   5
 10  17  15  25  -5   8
 11  19  16  32  -3  11
 12  23  18  43   1  16
 13  23  22  44   0  16
 14  26  22  46   0  16
 15  26  25  64   7  25
 16  30  25  65   6  25
```

## Complementary successors and a weighted charge

Use the [two shifted rows](https://github.com/eliottcassidy2000/math/commit/8f3f741681a72455623c8c15f555a2fabe5f1192) and [witness transfer](https://github.com/eliottcassidy2000/math/commit/c42f9a9f1a25780eca1bfa9d522cfe1c3b6cf6a4). The final parent addresses are a,b. Put u=Q(n−3), let c be the first address at n−3, B=Q(c+1), and let j=n−2−u. Define D=b+B−u−2 and E=a+Q(b−1)−u−1. Then
```
Q(j)=n−b−B,       P:=Q(j−1) ≤ E+Q(D+1) ≤ B+s,
s=E+b−u−1.
```
The bound Q(k)≤k follows from legality at k+1, and hence is available at every address used here. Note that this argument does **not** require D+1 to lie in the checked prefix, so B can grow with n.

If c>T then z=Q(c) is greater than h and at most u−1. Consider the two earlier differences x=B−z and y=Q(j)−P. They are attached to the actual consecutive pairs at c and j−1. We have the weighted inequality
```
2x + y ≥ n−b−s−2z ≥ n−[a+2b+Q(b−1)−4].
```
Thus the maximum difference is at least the claimed one-third bound. This is stronger than transferring only when B is below a fixed cutoff: the near-diagonal second successor is paid for by the very same B that funds the first successor.

For ratios, put R=max(B/z,Q(j)/P). Then B≤Rz≤RK, and Q(j)≤R(B+s). Adding yields n≤b+K R(R+1)+sR, so the table gives the asserted estimate. In particular for h=8 it reads n≤10R²+4R+5.

The known check for c≤T has only h=16 and (a,b,u,c,B)=(3,25,17,30,20). In this case P=17 and Q(j)=n−45, so the earlier difference is n−62 and the earlier ratio is (n−45)/17; these meet the respective table bounds for n≥129. All the displayed witness pairs occur after T and strictly before n in their applicable branches; the finite u bounds ensure this for j−1 and j.

## Exact finite table replay

```js
const q=[0,1,1];
for(let i=3;i<=128;i++){
  const a=i-q[i-1], b=i-q[i-2];
  if(a<1||b<2||Math.max(a,b)>=i) throw Error("illegal");
  q[i]=q[a]+q[b];
}
for(let h=8;h<=16;h++){
  const T=q.findLastIndex(x=>x<=h);
  const R=[]; let U=0;
  for(let a=1;a<=T;a++)for(let b=2;b<=T;b++)if(q[a]+q[b]<=h)
    for(let u=h+1;u<=a+q[b-1]-1;u++){
      U=Math.max(U,u);
      if(u>=h+2)R.push([u-1,a+2*b+q[b-1]-4,
                         a+q[b-1]-u-1+b-u-1,b]);
    }
  if(129-3-U<=T)throw Error("misordered witness");
  console.log(h,T,...R[0].map((_,i)=>Math.max(...R.map(z=>z[i]))));
}
```
For the one early-address branch, use the exact replay in the cited witness transfer. The bound is conditional on a first late return and does not prove eventual legality or nonoccurrence of low values. It gives a deterministic scale restriction rather than a statement about how frequently Q has large jumps.
