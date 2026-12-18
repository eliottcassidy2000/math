# The integral cokernel of the centered Mersenne exact-one operator

Use [Neményi's centered equation](./tournament-even-mersenne-affine-census-and-doubling-fixed-words.md) in [Euclid's coordinates](https://github.com/eliottcassidy2000/abstract-structures/blob/5a242a971b65ad88565717e24dbffe8cdd12e6d9/abstract-concepts/even-mersenne-centered-packings-affine-code-and-exact-defect-weight.md):
```
(LG)(t)=G(2t)+G(t)+G(t+1),    t mod N, N=2^m−1.
```
Assume m≥2 even. Let E,O count the even- and odd-length *nonzero* doubling orbits. Then
```
coker_Z L ≅ Z^E ⊕ (Z/2)^O.
```
This describes signed integer lifting for arbitrary reports, not binary lifting of arbitrary reports.

Write K for the integer vectors with coordinate sum zero, and D_s G(t)=G(t)−G(t+s). Both D_1 and D_2 induce isomorphisms Z^N/Z·1→K, since the step generates the cyclic address group. With P A(t)=A(2t), the exact integer identity is
```
D_1 L=(I+P) D_2.
```
The usual basis e_t−e_0 of K, t≠0, splits P into the nonzero doubling orbits. On an even orbit, I+P has torsion-free cokernel Z, measured by alternating sum. On an odd orbit its cokernel is Z/2, measured by parity of the sum. This is direct from the recurrence A(2t)=b(t)−A(t): after a full circuit either b's alternating sum is zero or the start is half that sum. The equation at zero follows from the other equations and augmentation zero.

It remains to check what quotienting by constants lost. For even m, N≡0 mod 3 and G(t)=1 if t≡1 mod 3, 0 otherwise, gives LG≡1 over the integers. Thus all integer constants were already in the image of L. Consequently the tests on b=D_1 h are jointly necessary and sufficient for an integer preimage of h. Choose A with (I+P)A=b, integrate by step two, and correct the residual constant using the period-three solution. In particular at 63 sites the report lattice has ten independent equality tests and two independent binary obstructions; at 255 sites it has 34 equality tests and no torsion obstruction. If m is a power of two, all nonzero orbits are even and the integer image is saturated in its rational span.

## Exact support rule for the binary fiber

At h≡1, a binary word has derivative entries in {−1,0,1}. The integer equation forces A(2t)=−A(t), so every odd orbit vanishes and every nonzero even-orbit amplitude is ±1. Choose a nonempty union S of even orbits and list its sites in cyclic step-two order. Give successive sites alternating signs; the necessary and sufficient condition is that these signs also flip under doubling inside each chosen orbit. If this holds, integration gives a 0/1 word after shifting its minimum to zero (the jumps alternate). Since LG is constant and the word is nonconstant binary, its value is 1 or 2. Complementation flips the value, so exactly one word from this support gives LG≡1. Conversely every binary solution is recovered by its derivative support. This eliminates all odd orbit coordinates and the weight search for an individual candidate: a support test plus normalization suffices.

The even/odd (nonzero) orbit counts for m=2,4,6,8,10,12,14 are (1,0),(4,0),(10,2),(34,0),(100,6),(348,2),(1162,18), respectively.

## Replay of arbitrary signed reports
```js
function solve(m,h){
 const N=2**m-1, seen=new Uint8Array(N), A=new Int32Array(N);
 let sum=0;
 for(let s=1;s<N;s++)if(!seen[s]){
   const orbit=[];let j=s;
   do{orbit.push(j);seen[j]=1;j=2*j%N;}while(j!==s);
   const b=orbit.map(j=>h[j]-h[(j+1)%N]);
   let z=0;
   for(const x of b)z=x-z;
   if(orbit.length%2 ? z%2!==0 : z!==0)return null;
   let v=orbit.length%2 ? z/2 : 0;
   for(let k=0;k<orbit.length;k++){A[orbit[k]]=v;sum+=v;v=b[k]-v;}
 }
 A[0]=-sum;
 const G=new Int32Array(N);let j=0,v=0;
 for(let i=0;i<N;i++){G[j]=v;v-=A[j];j=(j+2)%N;}
 if(v)throw Error("integration");
 const evalAt=j=>G[2*j%N]+G[j]+G[(j+1)%N];
 const lambda=h[0]-evalAt(0);
 for(let j=1;j<N;j+=3)G[j]+=lambda;
 for(let j=0;j<N;j++)if(evalAt(j)!==h[j])throw Error("lift");
 return G;
}
for(const m of [2,4,6,8,10]){
 const N=2**m-1;
 for(let r=0;r<30;r++){
   const G=Int32Array.from({length:N},(_,i)=>((Math.imul(i+37,r*87+633)>>>((i+r)%21))%29)-14);
   const h=G.map((_,j)=>G[2*j%N]+G[j]+G[(j+1)%N]);
   if(!solve(m,h))throw Error("miss");
 }
 if(m===6){const h=new Int32Array(N);h[1]=1;if(solve(m,h))throw Error("false positive");}
}
```
