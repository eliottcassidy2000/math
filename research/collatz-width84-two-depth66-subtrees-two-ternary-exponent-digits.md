# The width-84 depth-66 subtrees need at most two ternary exponent digits in the final check

In the [two width-84 subtree exclusions](https://github.com/eliottcassidy2000/math/blob/e787ebd6942e7a53d771c67220b8fe73c8079247/research/collatz-width84-two-residual-prefix66-subtrees.md), the five coarse gates and endpoint dyadic guard leave 1,192 and 1,143 rows. For the **second-stage** test, retest those rows with primes through 769 using just a *shared dyadic exponent class*. A row passes only if at least one of the four original dyadic exponent labels passes every prime (at compatible phase, not necessarily one glued odd-prime exponent). This drops **1,183 and 1,136** rows, leaving only **9 and 7**.

All 16 remaining rows can then be rejected *without the original odd-prime integrality mark*: keep parity and retain the ternary exponent residue mod 3 for 14 of them, and mod 9 for the other two. Retaining parity alone does not reject these 16 in this menu; one ternary digit still leaves the two exceptions. With the original integrality mark allowed, parity alone already rejects 14, but the same two exceptions still need mod 9. The exceptions are suffixes `010101111110111000` and `011110011111110000`; in the shortened final screen they die by primes 73 and 17. All last-stage rows die by 241. This is a **ternary exponent** read derived from the marked word's square-coordinate query, not a statement that the raw tape can discard all but two ternary carry digits.

This supplements, rather than replaces, the coarse gate stage: one coarse gate does use the original integrality mark. It verifies the same depth-66 subtrees, not the entire width-84 scan. It uses the [minimal disparate phase marks at width 83](https://github.com/eliottcassidy2000/math/blob/8853842f1a7f95d962b31045e522cc129e52ca7f/research/collatz-fixed-32-pair-length83-two-minimal-phase-vetoes.md), the [shared-dyadic-label bank](https://github.com/eliottcassidy2000/math/blob/bd9143c66cc2f8076dcc8f46354cc2a25104c72f/research/collatz-width83-minimum-dyadic-banks-for-free-count-prefixes.md), and the [small ternary prefixes at the shortening prime](https://github.com/eliottcassidy2000/math/blob/4f05eda7375089d2b14b0aafa5155887866e37a1/research/collatz-shortening-prime-minimal-ternary-veto-digits-through83.md). In the dyadic-only stage, four pass bits record which shared labels survive; in the last stage, generalized CRT projects the retained ternary and dyadic labels to each prime's norm-group bound.

### Replay

Use the pinned depth-66 replay up to the definition of `rows`, without its final `run` invocation. Append:

```js
function reduced(rows,H){
 const sv=new Uint8Array(H+1),ps=[];
 for(let p=2;p<=H;p++)if(!sv[p]){if(p>=5)ps.push(p);for(let j=p*p;j<=H;j+=p)sv[j]=1;}
 const pg=(a,b)=>b?pg(b,a%b):a,md=(a,p)=>(a%p+p)%p;
 function power(a,k,p){let r=1;for(;k;k>>=1,a=a*a%p)if(k&1)r=r*a%p;return r;}
 const G=ps.map(p=>{
 const d=p+(power(6,(p-1)/2,p)===1?-1:1);
 const mul=([a,b],[c,e])=>[(a*c+6*b*e)%p,(a*e+b*c)%p];
 const up=n=>{let r=[1,0],b=[5,2];for(;n;n>>=1,b=mul(b,b))if(n&1)r=mul(r,b);return r;};
 const K=pg(d,131072),w=up(K);
 const phase=[23573,64920,89109,130456].map(e=>{const z=new Set();let x=mul([1,1],up(e%K));for(let j=e%K;j<d;j+=K,x=mul(x,w))z.add(x[1]*x[1]%p);return [...z];});
 return [p,phase];});
 const M=15, V=[];
 for(const row of rows){let alive=M,firstAny=null,firstAll=null,stats=[];
 for(const [p,S] of G){const m=BigInt(p),F=Number(v_mod(BigInt(row.F),m)),A=Number(v_mod(BigInt(row.A),m)),B=Number(v_mod(BigInt(row.B),m));
 let pass=0;
 for(let i=0;i<4;i++)if(alive&(1<<i)){if(S[i].some(y=>{const t=F*((A*y+B)%p)%p;return !t||power(t,(p-1)/2,p)===1;}))pass|=1<<i;}
 if(pass!==alive){stats.push([p,alive,pass]);alive=pass;firstAny??=p;if(!alive){firstAll=p;break;}}
 }
 V.push([row.i,row.t[4].slice(-18),row.t[2],firstAny,firstAll,alive,stats]);
 }
 return V;
}

const dyadRows=reduced(rows,769);
const counts=[0,1].map(i=>dyadRows.filter(x=>x[0]===i&&x[5]).length);
if(counts.join()!=='9,7')throw Error('dyadic stage');
const candid=rows.filter((_,i)=>dyadRows[i][5]);
const pp=Array.from({length:765},(_,i)=>i+5).filter(p=>{for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true;});
const pw=(a,n,p)=>{let z=1;for(;n;n>>=1,a=a*a%p)if(n&1)z=z*a%p;return z;};
const G=pp.map(p=>{const d=p+(pw(6,(p-1)/2,p)===1?-1:1), a=[];let x=1,y=1;for(let e=0;e<d;e++){a.push(y*y%p);[x,y]=[(5*x+12*y)%p,(2*x+5*y)%p];}const sq=new Uint8Array(p);for(let r=0;r<p;r++)sq[r*r%p]=1;return [p,d,a,sq];});
const res=[];
for(const r of candid){const [F,A,B,H]=v_classes(r.t),data=[];
 for(const old of [false,true]){const v=[],pr=[];
 for(let k=0;k<=6;k++){const m=2n*3n**BigInt(k);
  const tuples=new Map;for(const [s,n] of H)for(const t of v_ES)for(const e of old?v_E:[0n]){
    const n0=v_gcd(n,m),q=old?14755320498n:1n;if((s-e)%v_gcd(n0,q)||(s-t)%v_gcd(n0,131072n)||(e-t)%v_gcd(q,131072n))continue;
    const T=[s%n0,n0,t,e,q];tuples.set(T.join(),T);}
  let lhs=[...tuples.values()],last=null;for(const [p,d,V,Q] of G){
   const D=BigInt(d),P=BigInt(p),fs=Number(v_mod(F,P)),as=Number(v_mod(A,P)),bs=Number(v_mod(B,P));
   const C=V.map(b=>Q[fs*((as*b+bs)%p)%p]);
   lhs=lhs.filter(([s,n,t,e,q])=>{const g1=Number(v_gcd(n,D)),g2=Number(v_gcd(131072n,D)),g3=Number(v_gcd(q,D)),x=Number(s%BigInt(g1)),y=Number(t%BigInt(g2)),z=Number(e%BigInt(g3));for(let j=x;j<d;j+=g1)if(j%g2===y&&j%g3===z&&C[j])return true;return false;});
 if(!lhs.length){last=p;break;}
  }
  v.push(lhs.length);pr.push(last);if(!lhs.length)break;
 }data.push([v,pr]);}
 res.push([r.i,r.t[4].slice(-18),r.t[2],data]);}

const tally=[{},{}];for(const [i,w,h,T] of res)for(let j=0;j<2;j++){
 const k=T[j][0].length-1;if(T[j][0].at(-1))throw Error('not closed');
 tally[j][k]=(tally[j][k]??0)+1;
}
if(JSON.stringify(tally)!=='[{"1":14,"2":2},{"0":14,"2":2}]')throw Error('precision');
if(Math.max(...res.map(r=>r[3][0][1].at(-1)))!==241)throw Error('prime ceiling');
```
