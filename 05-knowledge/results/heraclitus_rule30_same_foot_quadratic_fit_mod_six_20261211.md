# The exact Rule 30 same-foot quadratic-fit frequency

2026-12-11. **PROVED, for consecutive observations on one right-moving ray of Rule 30.** Extends [Fermat's affine-fit law](fermat_rule30_same_foot_affine_fit_mod_six_20261211.md) and uses its moving-frame maps and one-flip restriction.

On a fair initial tape, take m+1 ray bits at any increasing real marks. For all m≥13, the probability that a quadratic fits these bits with sup norm error strictly below 1/2 is
```
4^(−m) · c_(m mod 6),   c = (180,216,217,194,186,255).
```
The actual support restriction is deterministic: with two flips and enough quiet steps, all but one of the three quiet gaps are bounded. It is the addresses of the flips, not just a marginal flip probability, that explain the constant prefactor. This does not treat biased tapes, the single-seed center or the optimizer with deletions.

## List the long-gap templates

A binary word has a quadratic fit of error strictly below 1/2 iff it has at most two flips. One direction follows by counting sign changes of the polynomial minus 1/2. Conversely place simple roots in its change gaps, choose the leading sign, and scale down so its values at the sample sites give error less than 1/2.

Write the flags with exactly two flips as 0^a 1 0^b 1 0^c. The one-flip restriction from Fermat implies that b≥2 forces a,c≤1. The extra forbidden factors, certified exactly in the replay below, are
```
0110,   00 101 00000,   000000 101 00.
```
So if b=0, one of a,c is zero. If b=1, either a≤1 or c≤4; if c is 2 through 4, then a≤5. For m≥13 the resulting list has no overlaps. Writing the long quiet gap as 0^r, the ten prefix/suffix pairs (P,Q) in P 0^r Q are
```
(11,empty) (empty,11) (empty,101) (empty,1010) (101,empty)
(0101,empty) (1,1) (1,10) (01,1) (01,10).
```
Thus every permitted candidate is reduced to one arbitrarily long quiet gap, between fixed words of at most four flags.

## Why a constant-size transfer proves all lengths

In the moving frame let F(x)_i=x_i XOR (x_(i+1) OR x_(i+2)), and use indices starting at the first right-tape bit. A quiet run of r flags fixes exactly the next 2r bits to zero at its start. After that run the residual tail has been acted on by T^r, where T(x)_i=x_(i−2) XOR (x_(i−1) OR x_i) with a zero left boundary. These are the quiet-halo and shifted-map identities from the linked paper. They also let us check each forbidden word by enumerating only the tail following its initial zero halo.

Suppose P has length j and Q length k, and m=j+r+k. The word at time j begins with 2r zero bits followed by a tail of 2k bits. To invert j steps to time zero, pick the last two bits independently in each upper row, then reconstruct it right-to-left from the known row below. Each choice yields exactly one original window of length 2m. First reverse only the right tail to initialize one two-bit state for each upper row. In the remaining 2r columns the bottom bit is zero, so a fixed deterministic state update, from bottom to top, advances those pairs toward the first two bits of every upper row. Those pairs read P. Simultaneously T^r of the tail reads Q. One unit of r therefore applies two backward column transitions and one forward T to a state with just 2(j+k) bits.

For each of the ten templates the replay computes the entire state multiplicity histogram and finds equality at r=8 and r=14. Since the transition is deterministic this certifies period six at every r≥8 for those histograms, not merely for a finite list of observed output counts. For all m≥13 every template has r≥9. Summing exact two-flip counts and adding Fermat's affine numerator yields c. Every admissible initial window has fair weight 4^(−m).

## Finite certificate and replay in Node

Bits are stored least significant first. The three forbidden tests enumerate only 256, 65,536 and 1,024 residual words, respectively; the periodicity check uses full histograms.
```js
const F=x=>x^(x>>1|x>>2),T=(x,k)=>((x<<2)^(x|(x<<1)))&((1<<(2*k))-1);
const word=(x,k)=>{let w=0;for(let i=0;i<k;i++){if(x&3)w|=1<<i;x=F(x)}return w};
const step=(s,j)=>{let v=0,ns=0;for(let t=j-1;t>=0;t--){let q=(s>>(2*t))&3;v^=+(q>0);ns|=(v+2*(q&1))<<(2*t);}return ns;};
const make=(pre,post)=>{
  let j=pre.length,k=post.length;
  let a=[];let p=0,z=0;
  [...pre].forEach((c,i)=>p|=(+(c==="1"))<<i);
  [...post].forEach((c,i)=>z|=(+(c==="1"))<<i);
  for(let y=0;y<1<<(2*k);y++)for(let free=0;free<1<<(2*j);free++){
    let h=2*k,word=y,st=0;
    for(let t=j-1;t>=0;t--){
      let b=((free>>(2*t))&3)<<h;
      for(let i=h-1;i>=0;i--)b|=(((word>>i)&1)^+Boolean((b>>(i+1))&3))<<i;
      st|=(b&3)<<(2*t);word=b;h+=2;
    } a.push([st,y]);
  }
  return {a,j,k,p,z};
};

const types=[["11",""],["","11"],["","101"],["","1010"],
             ["101",""],["0101",""],["1","1"],["1","10"],["01","1"],["01","10"]];
function phase(p,q){
  const {a,j,k,p:pre,z:post}=make(p,q),H=[],C=[];
  for(let r=0;r<=14;r++){
    let h=Array(1<<(2*(j+k))).fill(0),cnt=0;
    for(let i=0;i<a.length;i++){
      const [s,y]=a[i];
      h[s+(y<<(2*j))]++;
      let v=0;for(let t=0;t<j;t++)v|=+Boolean((s>>(2*t))&3)<<t;
      if(v===pre&&word(y,k)===post)cnt++;
      a[i]=[step(step(s,j),j),T(y,k)];
    }
    H.push(h.join(","));C.push(cnt);
  }
  if(H[8]!==H[14])throw Error(["period",p,q]);
  return r=>C[r<8?r:8+(r-8)%6];
}
for(const [a,post] of [[0,"0110"],[2,"10100000"],[6,"10100"]]){
  const k=post.length,z=[...post].reduce((s,w,i)=>s+(+w<<i),0);
  for(let x=0;x<1<<(2*k);x++){
    let y=x;for(let j=0;j<a;j++)y=T(y,k);
    if(word(y,k)===z)throw Error(["forbidden",a,post,x]);
  }
}
const counts=types.map(([p,q])=>phase(p,q));
const affine=[15,16,13,17,14,15], expected=[180,216,217,194,186,255];
for(let m=13;m<=18;m++){
  const got=affine[m%6]+counts.reduce((s,f,i)=>s+f(m-types[i][0].length-types[i][1].length),0);
  if(got!==expected[m%6])throw Error([m,got]);
}
```
