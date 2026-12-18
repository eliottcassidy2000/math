# Six gaps are necessary for a fixed-base unbounded relocation family

The [modulus-33 consecutive-prime collision](https://github.com/eliottcassidy2000/math/blob/ea90fdaca819654aa61fd224f80562f97a08556a/research/heraclitus-gilbreath-unbounded-template-mod33-prime-collision.md) uses one fixed six-gap base and transfers an arbitrarily large increment between an early and a late address. Here is a fixed-base minimality proof and a census of that template through 300,000,000.

## Five gaps can separate first-zero depths, but not for unbounded increments

Fix positive half-gaps of height at most H. In two copies transfer the same positive increment m from interior address i to a later address j. Require the first left zeros to be distinct, both strictly after i, and both strictly before j. Number addresses and depth from zero and keep the first half-gap fixed, so i≥1.

For a tape of length at most five, the only possibilities are i=1, j=4 and hit depths 2 and 3. Write the first four base entries as (a,b,c,d). If m>3H, the early-edited copy has first difference row beginning
```
m+b−a, m+b−c, |d−c|.
```
Its second difference row begins |a−c| and m+b−c−|d−c|. The latter is bigger than H, the former at most H. Thus the early edit cannot first hit zero at depth 3. If it hits zero at depth 2, a=c; then the late-edited copy also hits zero at depth 2 unless it has hit even earlier, which is excluded by hypothesis. This contradiction proves the lower bound of six addresses for an unbounded increment on one bounded base. The previously published six-gap template (3,4,2,3,3,4) attains it symbolically with all positive increments; actual prime realizations for unbounded increments are still conditional. This does not contradict the [five-gap actual pair at a fixed small increment](https://github.com/eliottcassidy2000/abstract-structures/blob/a42e4464e40008339d8157fc6c04c010519200c2/abstract-concepts/gilbreath-prime-half-gap-relocation-unsigned-first-zero.md).

## Exact consecutive-prime census for this template

There are 16252324 odd primes in the search range. Among all six-gap windows made from them, the early edit occurs at 17 distinct positive moduli and the late edit at 19. Their intersection is
```
3, 5, 6, 8, 9, 11, 14, 15, 18, 20, 21, 23, 24, 26, 29, 30, 33
```
The maximum for this one template and cutoff remains 33, and is not an all-shape maximum. In particular modulus 30 already occurs in both directions, with verified starts 34,841,693 and 246,363,053 and common span 98. All ten largest common moduli are independently checked by trial division of every integer in both supporting intervals and by an unsigned triangle replay.

## Archive connections

- [Square-sum sheet seam](https://github.com/eliottcassidy2000/math/blob/96d6a863941698740632680e5f8983a7365522e5/05-knowledge/results/square_sum_odd_sheet_seam_and_chanpak_cube_selector_20261209.md): the late edit has to stay outside both causal cones, not merely have the same weight.
- [Golay centroid support split](https://github.com/eliottcassidy2000/math/blob/96d6a863941698740632680e5f8983a7365522e5/05-knowledge/results/lagrange_golay_89_mathieu_centroid_prime_torsion_seam_20261212.md): matching a support histogram does not identify the marked residual; the inequality above uses the two local named differences.
- [Marked matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md): the sixth address leaves room for a new row to process the asymmetry without moving the retained early entries.

This is a finite census and a symbolic carrier bound, not a theorem about prime-gap maxima or the prime-2 boundary.

```js
const N=300_000_000, oddCount=Math.floor((N+1)/2), C=new Uint8Array(Math.ceil(oddCount/8));
const get=i=>(C[i>>3]>>(i&7))&1, mark=i=>{C[i>>3]|=1<<(i&7)};
mark(0);for(let p=3;p*p<=N;p+=2)if(!get(p>>1))for(let j=(p*p)>>1;j<oddCount;j+=p)mark(j);
const A=new Map(),B=new Map();let w=[0,0,0,0,0,0],prev=3,np=1;
for(let p=5;p<=N;p+=2)if(!get(p>>1)){
 np++;const g=(p-prev)/2;prev=p;
 w[0]=w[1];w[1]=w[2];w[2]=w[3];w[3]=w[4];w[4]=w[5];w[5]=g;
 if(w[0]!==3||w[3]!==3||w[4]!==3)continue;
 if(w[1]>4&&w[2]===2&&w[5]===4&&!A.has(w[1]-4))A.set(w[1]-4,p-2*(w[1]+15));
 if(w[1]===4&&w[2]===2&&w[5]>4&&!B.has(w[5]-4))B.set(w[5]-4,p-2*(w[5]+15));
}
const Cmn=[...A.keys()].filter(m=>B.has(m)).sort((a,b)=>a-b);const top=Cmn.slice(-10).map(m=>[m,A.get(m),B.get(m)]);
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true};
const tri=a=>{const r=[a];while(a.length>1){a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));r.push(a)}return r};
const witnesses=top.map(([m,a,b])=>{
 const ws=[[3,4+m,2,3,3,4],[3,4,2,3,3,4+m]], ts=ws.map(tri);
 if(ts[0].findIndex(r=>r[0]===0)!==4||ts[1].findIndex(r=>r[0]===0)!==3||ts[0].some((r,i)=>r.some((v,j)=>(v-ts[1][i][j])%m)))throw Error("triangle");
 return ws.map((w,i)=>{const p=[i?b:a];for(const g of w)p.push(p.at(-1)+2*g);const q=[];for(let n=p[0];n<=p.at(-1);n++)if(prime(n))q.push(n);if(q.join()!==p.join())throw Error("window");return p;});
});
console.log({N,np,A:A.size,B:B.size,Cmn,top,witnesses});
```
