# The deepest nonbinary right-edge gate has an exact two-parity test

**PROVED.** Write the old normalized right edge as a list of nonnegative drivers. An append acts on its current value by (vmapsto |v-a|) at driver (a). The next edge records the input and all successive outputs. Call a position of that next edge *dominating* when its value exceeds one plus the sum of all entries below it. The [gap-hole criterion](https://github.com/eliottcassidy2000/math/blob/eedfb1f5a9f3944d1b895cb2cea24b24f0346d8a/research/gilbreath-leading-one-exact-gap-hole-criterion.md) makes this the obstruction to its accepted interval being anchored at zero, given that the current leading entry survived.

Let (b_1,ldots,b_m) be the old drivers *below* a particular driver (a). Count even and odd **nonempty prefix sums** of the suffix, giving (E) and (O). If (ale 1+min(E,O)), no append can make its new entry at that position dominate. When (a) is the deepest driver above one, this bound is **exact over all local input values**, even if we demand that the append's leading test already passes. The maximum excess at that position is (a-1-min(E,O)), attained at one of the inputs (a,a+1). A local input may not be reachable from the actual next prime after the preceding folds.

## Proof

Set (u=|v-a|), (u_0=u), and (u_i=|u_{i-1}-b_i|). The new edge below (v) is (u_0,u_1,ldots,u_m). In every case (v-ule a). Also (u_iequiv u+sum_{rle i} b_rmod 2). Therefore the excess satisfies
```
v - 1 - sum(u_0,...,u_m) <= a - 1 - (O if u even, E if u odd).
```
For binary (b_i), choosing (v=a) makes (u=0), and choosing (v=a+1) makes (u=1). Both trajectories stay binary, so the indicated inequality is an equality, and both finish with a passing terminal value. No assumption of random gaps is used. After this deepest nonbinary gate, all driver values are at most one, so their corresponding new positions cannot dominate: (vle1+|v-b|) immediately. The terminal position is good whenever the current append passes.

A weaker statistic is the count (k) of odd suffix drivers: the prefix parity toggles (k) times, so (E,Ogelfloor k/2floor). Thus (kge2(a-1)) suffices even for a nonbinary suffix. For example, a lower bound on the parity weight from the [aligned Pascal depth-class certificate](https://github.com/eliottcassidy2000/math/blob/4c88dabf099dc34fc8a526c43155972a9c73d2fc/research/gilbreath-prime2-aligned-parity-rank-deep-driver-fence.md) gives a fence on dominance of the *next* edge, distinct from the driver's old-edge fence. It does not certify actual next gaps or all upper gates. The use of absolute integer magnitudes, rather than parity alone, is needed to decide cases outside the inequality. This is consistent with the distinction between actual primes and model control in [Chase–Hunter–Tao](https://arxiv.org/html/2607.08712v1).

## Actual small-prefix check

For every odd-prime endpoint through 100,000, run the exact deepest-driver test. Of 9,591 endpoints, 9,560 have a nonbinary driver and only one fails the universal deepest-gate test: **29**, with (a=3), suffix parity counts (E=1,O=6), and depth zero. Of all currently passing appends, the only one that creates dominance there is half-gap **4**, going to 37. The actual next prime 31 uses half-gap 1 and is safe. The weaker pure odd-count test fails at two endpoints. This independently compresses the [skipped-prime example](https://github.com/eliottcassidy2000/math/blob/e9d3f989bc4db3e87287edbc7313dbcd6f4a6da3/research/gilbreath-prime2-reverse-fold-gap-interval.md). The finite test does not prove that every local bad input skips a prime, nor that upper gates can never dominate.

```js
function lastGate(a, tail, v){
 let u=Math.abs(v-a), b=u,cost=0;
 for(const t of tail){b=Math.abs(b-t);cost+=b;}
 return {terminal:b, fails:v>1+u+cost}
}
function counts(tail){let p=0,c=[0,0];for(const z of tail){p^=z&1;c[p]++;}return c}
for(let n=0;n<=9;n++)for(let bits=0;bits<1<<n;bits++){
 const t=Array.from({length:n},(_,i)=>bits>>i&1), c=counts(t), k=t.reduce((a,b)=>a+b,0);
 for(let a=2;a<=15;a++){
   let ok=true;
   for(let v=0;v<=a+k+1;v++){const s=lastGate(a,t,v);if(s.terminal<=1&&s.fails)ok=false;}
   if(ok!==(a<=1+Math.min(...c)))throw Error("binary sharpness");
 }
}
const M=100000,S=new Uint8Array(M+1),P=[];
for(let p=3;p<=M;p+=2)if(!S[p]){P.push(p);for(let j=p*p;j<=M;j+=2*p)S[j]=1;}
const A=new Int32Array(P.length);let hot=0,weak=0,strong=0,badActual=0;
const first=[];
for(let i=1;i<P.length;i++){
 let y=(P[i]-P[i-1])/2,h=-1;
 for(let j=0;j<i-1;j++){let z=Math.abs(y-A[j]);A[j]=y;if(y>=2)h=j;y=z;}A[i-1]=y;if(y>=2)h=i-1;
 if(h<0)continue;hot++;
 let c0=0,c1=0,k=0,par=0;for(let j=h+1;j<i;j++){k+=A[j];par^=A[j];if(par)c1++;else c0++;}
 if(k<2*A[h]-2)weak++;
 if(Math.min(c0,c1)<A[h]-1){strong++;if(first.length<5)first.push([P[i],A[h],h,k,c0,c1]);
   if(i+1<P.length){let v=(P[i+1]-P[i])/2;for(let j=0;j<h;j++)v=Math.abs(v-A[j]);const q=lastGate(A[h],A.slice(h+1,i),v);if(q.terminal<=1&&q.fails)badActual++;}
 }
}

if(P.length!==9591||hot!==9560||weak!==2||strong!==1||badActual||
   JSON.stringify(first)!=='[[29,3,0,2,1,6]]')throw Error("prime census");
const skipped=[0,1,2,3,4,5,6].filter(v=>lastGate(3,[1,0,0,0,0,0,1],v).fails);
if(skipped.join()!=="4")throw Error("29 control");
```
