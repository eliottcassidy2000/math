# The unrestricted nonhalting depth-eleven minimum is 1,008

The apparent nonabelian loophole closes already at depth ten. Every depth-ten model of the marked nonhalting triangular clock has **commuting translation conjugates**. Consequently the [rank-four abelian census](https://github.com/eliottcassidy2000/math/blob/28e62e447e825e58f5fd6b98c50d52897fd6149c/research/gauss-triangular-clock-depth-eleven-abelian-minima-and-nonquotient-tie.md) is exhaustive for depth eleven: its unrestricted minimum is **1,008**. The minimizing model need not be a genuine quotient; the extra abelian carry still survives until depth twelve.

## Three ten-letter gluing relations force all commutators

Name the six cyclic conjugates of a by A,B,C,D,E,F. The phase has b⁶=1; every cyclic neighboring pair commutes, from length-eight tests. A representative ten-letter test is
`a b a b² a⁻¹ b a⁻¹ b²`;
its counts are +1 at heights 0,1, −1 at heights 3,4, and the walk closes both phases. It gives AB=DE. Conjugating gives BC=EF and CD=FA.

Because D and E commute, the first identity gives D=E⁻¹AB, and the second gives F=E⁻¹BC. Substitute both into the third:
```
 C E⁻¹ A B = E⁻¹ B C A = E⁻¹ C A B.
```
The last equality only moves B past its two neighbors. Right cancellation of AB gives CE⁻¹=E⁻¹C. Shifting this equality proves all distance-two commutations. Now CD=FA, and F commutes with A, C commutes with A; thus D=C⁻¹FA commutes with A. Shifting again proves all opposite commutations. No extra eleven-letter test, nilpotence assumption, solvability assumption, or finite bound was needed.

## Enumeration and scope

The six commuting names with the three gluing equations have the rank-four cyclic lattice `Z[X]/((X+1)(X³−1))`: the representative equation is 1+X−X³−X⁴ and its shifts, and b acts by X. The quotient by the translation subgroup has order six: if b^k belonged to the abelian translations for k=1,2,3 (the proper phase possibilities), the word [b^k,a] of length 2k+2≤8 would vanish, contrary to the true model. It follows that the group order is six times a shift-invariant lattice index. The matrix enumeration below independently confirms the four index-168 winners and no smaller one. The count forbidden list is taken from the genuine nonhalting group's length-eleven tests, while the candidate lattice quotient is allowed to retain the missing rank-four carry.

```js
function run(cap){
const P=[[1,0,0,0]],shift=v=>[v[3],v[0]+v[3],v[1],v[2]-v[3]];
for(let k=1;k<6;k++)P.push(shift(P[k-1]));
let F=new Map([["0,0,0,0,0",[0,0,0,0,0]]]),seen=new Map(F);const bad=[];
for(let dep=1;dep<=11;dep++){const next=new Map();for(const v of F.values()){
const j=v[4],p=P[j];const es=[v.slice(0,4).concat((j+1)%6),v.slice(0,4).concat((j+5)%6),v.slice(0,4).map((x,i)=>x+p[i]).concat(j),v.slice(0,4).map((x,i)=>x-p[i]).concat(j)];
for(const e of es){const k=e.join();if(seen.has(k))continue;seen.set(k,e);next.set(k,e);
if(e[4]===0){const [a,b,c,d]=e;if(a-b+c-d||a-c+d||b-c)bad.push(e.slice(0,4));}}
}F=next;}
bad.sort((a,b)=>Math.max(...a.map(Math.abs))-Math.max(...b.map(Math.abs)));
let best=Infinity,win=[],nH=0,nC=0;
for(let d0=1;d0<=cap;d0++)for(let d1=1;d0*d1<=cap;d1++)if(d0%d1===0)
for(let d2=1;d0*d1*d2<=cap;d2++)if(d1%d2===0)
for(let d3=1;d0*d1*d2*d3<=cap;d3++)if(d2%d3===0){
 const D=[d0,d1,d2,d3],vol=d0*d1*d2*d3;if(vol>best)continue;
 const H=[[d0,0,0,0]];
 const mod=(x,d)=>((x%d)+d)%d;
 function inH(vec){const v=vec.slice();for(let i=3;i>=0;i--){if(v[i]%D[i])return false;const k=v[i]/D[i];for(let t=0;t<i;t++)v[t]-=k*H[i][t];}return true;}
 function next(j){
  if(j===4){nH++;if(!inH(shift(H[3])))return;nC++;if(bad.some(inH))return;if(vol<best){best=vol;win=[];}win.push(H.map(v=>v.slice()));return;}
  const u=shift(H[j-1]),q=D[j-1]/D[j],v=Array(4).fill(0);v[j]=D[j];
  function sub(i,w){
   if(i<0){H[j]=v.slice();next(j+1);return;}
   for(let h=0;h<D[i];h++){if(mod(w[i]-q*h,D[i]))continue;v[i]=h;const k=(w[i]-q*h)/D[i];
   const nw=w.slice();for(let t=0;t<i;t++)nw[t]-=k*H[i][t];sub(i-1,nw);}
  }
  sub(j-1,u);
 }
 next(1);
}
return {best,win,nH,nC,states:seen.size,bad:bad.length};
}
const r=run(168);
if(r.best!==168||r.win.length!==4||r.nC!==1650||r.bad!==2342)
 throw Error(JSON.stringify(r));
```

For orientation, index 168 gives order 1,008, matching [Euler's genuine quotient](https://github.com/eliottcassidy2000/math/blob/075a8b1510174c134c26fa3bf6155b167b6b8417/research/euler-triangular-depth-eleven-exact-genuine-quotient-minimum.md), and the abelian nonquotient in the first link ties it. The terminated branch at order five has the distinct unrestricted minimum 1,110 [proved by Hardy](https://github.com/eliottcassidy2000/math/blob/94e4938b9652c0c53f226c0c64115b485930e33d/research/hardy-triangular-halt-order-five-forces-quotient-at-eleven.md). This resolves the finite local model comparison at eleven, not halting encoded in finite-table automorphism towers.
