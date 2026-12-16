# Cap three: the first turn is enough to price every even transport route

This joins the [cap-three second-color rule](https://github.com/eliottcassidy2000/math/blob/7bde967677482b7f4c60e4ed8afac927465eebb1/research/gilbreath_cap_three_gated_second_color_and_sharp_dyadic_lifetime_20261214.md) to the [cap-two first-hit transfer](https://github.com/eliottcassidy2000/math/blob/3f173cb6e00673a6a7c53895c369d97ed83d3c92/research/gilbreath-cap-two-first-hit-phase-transfer.md). In an arbitrary cap-three ancestor cone, the exact value-two marker can be evaluated with only the parity tape and the initial intermediate-address mask, without evolving the integer heights above it. This applies to a genuine prime-gap cone *if* that cone is capped at three.

Let X_s(i) be row s, and let C_s(i) record whether [i,i+s] contains a top-row 1 or 2. C is known from the intermediate-address mask. A cell of height 2 can be injected at the top if X_0(i)=2, and at positive time s if exactly one parent is contaminated (C=1) and the child is even. At subsequent steps its mark propagates by XOR only through even-even and contaminated-contaminated mergers. There is no injection with zero or two contaminated parents. This is the inhomogeneous second-color rule of the cited note.

For an injected mark at (s,i) and apex at (s+L+R,i−L), parity gates either allow every geometric transport route or none: the whole row-s string [i−L,i+R] must be even, as in the cap-two proof. For contamination gates, the exact count modulo two is as follows. L means an extension to the left of the original ancestor interval, R an extension to the right.

* With L=R=0 the coefficient is one.
* Left-first paths contribute nothing unless C_s(i−1)=1. If R=0 and L>0 there is just one such path. Otherwise group them by the length a≥1 of the initial left run. The first right step is legal exactly when C_(s+a)(i−a+1)=1. Its contribution is the parity of binomial(L+R−a−1,R−1). Sum over 1≤a≤L.
* Right-first paths are the reflected formula: need C_s(i+1)=1; the first left step after a right steps needs C_(s+a)(i−1)=1. In the mixed case use binomial(L+R−a−1,L−1), with 1≤a≤R.

Indeed the sibling interval for an extension in a fixed direction only enlarges on subsequent extensions in that direction, allowing displacement outwards on that side and only enlarging its opposite boundary. So once that direction has passed one contamination gate, it never fails again. The first turn establishes the other direction's gate. The count of continuations then has no additional contamination restriction. XOR these weights over all marked sources in the ancestor cone, keeping only those with the even row interval above. This gives the exact value-two bit. The first-turn gates are monotone in a because the newly expanded sibling intervals are nested. Thus the mixed sum can also be evaluated by a single binomial: if the gate first opens at a=A, its suffix sum is binomial(L+R−A,R), by hockey-stick (or the reflected expression).

The weighted Young boundary is more informative than keeping only the first good source, just as in the Collatz compiler: it remembers which side opened the door and when. This does not bound prime-gap heights or prove the cancellation of the resulting XOR at a prime wall.

## Exhaustive finite replay
```js

function check() {
 const luc=(a,b)=>b>=0&&b<=a&&(a&b)===b;
 const kernel=(C,s,i,L,R)=>{
   if(!L&&!R)return 1;
   let w=0;
   if(L&&C[s][i-1]){
     if(!R)w^=1;
     else for(let a=1;a<=L;a++)if(C[s+a][i-a+1]&&luc(L+R-a-1,R-1))w^=1;
   }
   if(R&&C[s][i+1]){
     if(!L)w^=1;
     else for(let a=1;a<=R;a++)if(C[s+a][i-1]&&luc(L+R-a-1,L-1))w^=1;
   }
   return w;
 };
 let n=0;
 for(let k=0;k<16384;k++){
  let K=k;const X=[Array.from({length:7},()=>{let d=K%4;K>>=2;return d})];
  for(let t=1;t<7;t++)X.push(X[t-1].slice(1).map((a,i)=>Math.abs(a-X[t-1][i])));
  const C=X.map((r,t)=>r.map((_,i)=>X[0].slice(i,i+t+1).some(x=>x===1||x===2)));
  for(let t=0;t<7;t++)for(let x=0;x<7-t;x++){
   let ans=0;
   for(let s=0;s<=t;s++){
    const k=t-s;
    if(X[s].slice(x,x+k+1).some(z=>z%2))continue;
    for(let j=0;j<=k;j++){
     const i=x+j,inj=!s?X[0][i]===2:C[s-1][i]!==C[s-1][i+1];
     if(inj)ans^=kernel(C,s,i,j,k-j);
    }
   }
   if(ans!==+(X[t][x]===2))throw Error(JSON.stringify({k,t,x,ans,X,C}));
   n++;
  }
 }return n;
}
if(check()!==458752)throw Error("census");
```
