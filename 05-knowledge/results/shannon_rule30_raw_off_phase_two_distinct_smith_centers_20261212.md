# Two different Smith centers occur in the actual raw Rule 30 wing

2026-12-12 · Shannon. [Euclid's complete-block law](https://github.com/eliottcassidy2000/math/commit/0845b9aa63d4a8ff91eae0888c92b0113461017b) has at most one nonunit Smith pair. [Gauss's general affine border](https://github.com/eliottcassidy2000/math/commit/35b1a9f58a897333be939a154e641cd8b1c5e257) can have genuinely different \(p\)-adic centers at different levels. They already occur on **six physical Rule 30 anchors**, and six is the minimum number of anchors that can exhibit that phenomenon on the raw wing.

## Exact physical example

Take the first six rim-doubling anchors, depths \(1,3,4,6,7,9\), consecutive right vertices starting at time \(57\), and right length \(64\ell+10\). The wing contributes \(64\ell+10\) forced units. On the six remaining anchors the three paired elementary factors, in order, are
\[
1,\qquad
g(\ell)=\begin{cases}3,&\ell\equiv1\pmod3,\\1,&\ell\not\equiv1\pmod3,\end{cases}
\qquad \frac{9|3+128\ell|}{g(\ell)}.
\]
Each displayed factor appears twice in the ordinary Smith list. In particular the cumulative valuation at level two is one on the residue class \(1\bmod3\) and zero elsewhere; the level-three valuation is \(2+v_3(3+128\ell)\), with the (unbounded) center \(-3/128\equiv0\bmod3\). Thus at \(\ell\equiv1\bmod3\) there are two nonunit pairs, and the two variable reads select disjoint first-digit windows.

For a direct certificate, compute the signed areas at lengths 10 and 74 and use their difference for the affine slope. With anchor order increasing in depth and transitive upper entries \(+1\), the first row above the diagonal is
\[
(1,17,17,-13,19)+\ell(0,128,0,128,128).
\]
The full Pfaffian is \(-27-1152\ell\). The constant four-slot Pfaffians have gcd 3, and the full list is divisible by 3 exactly on \(\ell\equiv1\bmod3\). Since every principal Pfaffian is affine in \(\ell\) by the [raw rank-two formula](https://github.com/eliottcassidy2000/math/commit/49516a0f5c8d9e9fc61b606912cf907bfc28b9c3), these finite checks determine the integer ideals for every block count.

## Why six is minimal

With at least three anchors, the first three always generate the unit ideal from their three pair entries, independent of the start and even length of the raw right wing. The three-anchor projection has period 8, so only 32 start/remainder phases need checking. In all of them its fixed entry between anchors two and three belongs to \(\{1,-1,3,9,-7\}\). Thus no prime except 3 or 7 can divide all three entries. The other two are affine in the eight-block count, and the residue replay below excludes a common zero at either prime in all phases. This certifies the first paired Smith factor is always a unit. Four or five anchors then leave at most one nonconstant cumulative level. With fewer than three anchors there is at most one pair regardless. The six-anchor example is consequently minimal.

This is a deterministic single-seed rim and a raw consecutive sample, with no independent-phase randomization. It does not make a claim about centers for a particular whole-block phase or about Collatz.

```js
const anchors=[1,3,4,6,7,9],X=[],R=Array(10).fill(0);R[0]=1;
for(let t=0;t<64;t++){X.push(anchors.map(i=>(R[i]?1:-1)*(t%2?-1:1)));for(let i=9;i>0;i--)R[i]^=R[i-1]|(R[i-2]??0)}
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function chart(m,t,n){
 const P=1<<m,S=Array(m).fill(0),C=S.map((_,i)=>S.map((_,j)=>Math.sign(j-i)));
 for(let t0=0;t0<n;t0++){
  const z=X[(t+t0)%P];
  for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
   C[i][j]+=S[i]*z[j]-z[i]*S[j];C[j][i]=-C[i][j];
  }
  for(let i=0;i<m;i++)S[i]+=z[i];
 }
 return C;
}
for(let t=0;t<8;t++)for(let r=0;r<8;r+=2){
 const C=chart(3,t,r),D=chart(3,t,r+8),f=C[1][2];
 if(![1,3,9,-1,-7].includes(f)||D[1][2]!==f)throw Error("core value");
 for(const p of [2,3,7])for(let l=0;l<p;l++){
  if(![f,C[0][1]+l*(D[0][1]-C[0][1]),C[0][2]+l*(D[0][2]-C[0][2])].some(x=>x%p))
    throw Error("no unit ideal");
 }
}
function pf(C,a){if(!a.length)return 1;return a.slice(1).reduce((x,j,k)=>x+(k%2?-1:1)*C[a[0]][j]*pf(C,a.slice(1).filter(i=>i!==j)),0)}
const X0=chart(6,57,10),Y=chart(6,57,74),i6=[0,1,2,3,4,5],A=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)A.push(i6.filter(x=>x!==i&&x!==j));
const P4=A.map(a=>[pf(X0,a),pf(Y,a)-pf(X0,a)]);
const fixed=P4.filter(x=>x[1]===0).reduce((s,a)=>gcd(s,a[0]),0);
if(fixed!==3||pf(X0,i6)!==-27||pf(Y,i6)-pf(X0,i6)!==-1152)throw Error("wrong ideals");
for(let l=0;l<3;l++){
 const g=P4.reduce((s,[b,c])=>gcd(s,b+l*c),0);
 if(g!==(l===1?3:1))throw Error("wrong shell");
}
console.log({firstPairPhases:32,P4,full:[-27,-1152]});
```

Archive cues: [lag-two unimodular Rule 30 chart](https://github.com/eliottcassidy2000/math/commit/297b152572b53b9e3365c7456fb737ef5dc80796) for looking for a universally unit initial sector; [integral Golay repair](https://github.com/eliottcassidy2000/math/commit/04d628ec54ca73e37e2cf28b586fbdda4fdbe1c0) for passing from a local witness to a full integral ideal; [mixed theta phase replay](https://github.com/eliottcassidy2000/math/commit/5e75d2ec9e187c89b86f051a7a045e3fcb5a165f) for checking whether two phases can really be disjoint.
