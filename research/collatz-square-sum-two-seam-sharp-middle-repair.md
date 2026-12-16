# A one-vertex square-sum repair across two signed Collatz seams

The [alternating square-height ladder](https://github.com/eliottcassidy2000/abstract-structures/blob/525ae5f04c9dfb3971bf4cd8dd517b69e7a6f29c/abstract-concepts/collatz-square-guard-first-spill-94-to-96.md) has a literal 3–4–5 edge and a failed next edge. The following prices the one-label change needed to make **both** edges hold on a fixed three-packet rung. It is an integer graph-label repair, not a change to the Collatz dynamics, not a claim about a first-spill rival, and not a universal square-sum graph distance statement.

## Statement and graph model

Write A=OOE for the signed shortcut on either rail s=±1. In translated height x+5s it multiplies by 9/8. Take k=3 and square parameter m=(r/4)^2, with r≡4 mod 8, on the two arms whose translated heights start at 512m and 1024m. Read the square from the larger arm at row 0, the smaller at row 1, and the larger at row 2. The roots are 8r, 6r, 9r. The original labels, without the shift, are (8r)^2−5s, (6r)^2−5s and (9r)^2−5s. One may alter only the middle label by an integer δ while holding the endpoints fixed.

**Sharp lower envelope:** every change that makes both sums squares satisfies |δ|≥160r−64−10s. Equality occurs for infinitely many r, even among r divisible by 19 (the shared mod-19 table quotient). On both rails the preferred middle change is negative. On the plus rail the first displayed attaining r is 396, with |δ|=63,286; no minimality-in-r claim is needed.

## Pell reduction and exhaustive small-j obstruction

The sums after the change are 100r²+c and 117r²+c, where c=δ−10s. Write the nonnegative first square root as 10r+j. Then
     
    c = 20rj + j²,
    y² = 117r² + 20rj + j²,
    (117r+10j)² − 13(3y)² = −17j².
 
The branch j=0 is impossible since 117 is nonsquare. For 1≤|j|≤7 we prove no r≡4 mod 8. For these j we have X=117r+10j>0 and can choose Z=3|y|>0. Multiplication by the norm-one unit 649+180√13 preserves the norm, and its matrix on (X,Z) is [[649,2340],[180,649]]. To see completeness without a Pell solver, let λ=X+Z√13. Under inverse powers of the unit, reduce λ to [√(17j²), (649+180√13)√(17j²)). Then X≥0 and the immediately preceding X is negative, i.e. 649X<2340Z. Combining this with X²=13Z²−17j² yields 13Z²<17j²·649². This lists all reduced starting pairs by a short finite loop. It does not require the unit to be fundamental.

Integer reconstruction and the dyadic/seam guards use the residues modulo M=117·8·19: X−10j divisible by 117, Z divisible by 3, then r=(X−10j)/117≡4 mod 8 and optionally r≡0 mod 19. The unit matrix to the 260th power is the identity mod M. The residue loop finds no admissible pair for any 1≤|j|≤7 even **without** the seam. At j=±8 each sign has 26 marked reduced-pair/power states surviving with the seam (a census of states, not a claim of 26 distinct r progressions).

Since 10r+j≥0, the first square increases with j on the permitted range. Thus among all |j|≥8 the least possible absolute correction is at j=−8: its δ is −160r+64+10s, and at j=+8 the magnitude is larger. Any candidate with larger |j| on either side costs more. At j=−8 take the reduced pair (28,12), norm −1088. One unit step gives r=396 and y=4276. Thirteen steps gives r=9041446706479930422577743936372531248076, divisible by 19 and congruent to 4 mod 8. Adding 260 unit steps any number of times preserves both guards, and gives genuinely increasing positive solutions and labels. On each arm modulo 19 the signed table size 4x+s equals 4(x+5s)−19s, so this m forces the seam at all the sampled boundaries. The proof prices arithmetic relabeling, not the production of smaller Collatz sources.

## Exact replay

```js
const M=117*8*19, mod=x=>(x%M+M)%M;
const U=([x,z])=>[mod(649*x+2340*z),mod(180*x+649*z)];
const V=([x,z])=>[649n*x+2340n*z,180n*x+649n*z];
const ck=q=>{if(!q)throw Error("check failure")};
let a=[1,0],b=[0,1];for(let i=0;i<260;i++){a=U(a);b=U(b)}
ck(a.join()==="1,0"&&b.join()==="0,1");
for(let j=-8;j<=8;j++){
 if(!j)continue;
 let count=0,seam=0;
 for(let Z=1;13*Z*Z<17*j*j*649*649;Z++){
   const n=13*Z*Z-17*j*j;
   if(n<0)continue;
   const X=Math.floor(Math.sqrt(n)); // exact square tested below in the small integer range
   if(X*X!==n||649*X>=2340*Z)continue;
   let f=[mod(X),mod(Z)];
   for(let i=0;i<260;i++){
     const [u,v]=f;
     if((u-10*j)%117===0&&v%3===0){
       const r=((u-10*j)/117+152)%152;
       if(r%8===4){count++;if(r%19===0)seam++}
     }
     f=U(f);
   }
 }
 if(Math.abs(j)<8)ck(count===0&&seam===0);
 else ck(count>0&&seam===26);
}
for(const k of [1,13,273]){
 let p=[28n,12n];for(let i=0;i<k;i++)p=V(p);
 ck((p[0]+80n)%117n===0n&&p[1]%3n===0n);
 const r=(p[0]+80n)/117n,y=p[1]/3n;
 ck(r%8n===4n&&(k===1||r%19n===0n));
 ck(y*y===117n*r*r-160n*r+64n);
 for(const s of [-1n,1n]){
   const x=512n*(r/4n)**2n-5n*s;
   const T=z=>z%2n===0n?z/2n:(3n*z+s)/2n;
   const A=z=>T(T(T(z)));
   const L=2n*x+5n*s,J=A(x),K=A(A(L));
   ck(L===(8n*r)**2n-5n*s&&J===(6n*r)**2n-5n*s&&K===(9n*r)**2n-5n*s);
   const delta=-160n*r+64n+10n*s;
   ck(J+delta>0n&&L+J+delta===(10n*r-8n)**2n&&J+K+delta===y*y);
 }
}
console.log("square-sum repair and signed packet witnesses pass");
```
