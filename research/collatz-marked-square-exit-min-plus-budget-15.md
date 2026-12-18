# A finite marked-state potential gives fifteen moves per Collatz square mark

This improves [the 99/7 budget](https://github.com/eliottcassidy2000/math/blob/55802681fbe08e095b27023907c202597d3ab7ae/research/collatz-square-exit-zero-surplus-blocks-99-over-7.md). If an ordinary positive Collatz cycle has k odd steps, h total halvings and m actual square-sum odd-to-odd marks, then **k+h≥15m**. On [Banthia's stated ratio inputs](https://github.com/anotb/collatz-density/blob/main/cycles/README.md), fewer than **17.234%** of odd sites can be marked. No existence or period decision follows.

## Keep the named residue and source exponent together

Use the [thirteen-move proof](https://github.com/eliottcassidy2000/math/blob/e3718cf13bde89929935459f5b9ea8567b3472c3) for the two facts about 12-move segments: the only word is (2,1,2,3) and its successor starts with exponent ≥20, so that successor costs at least 27 moves. Pair each such segment with its successor (the pairs are disjoint), replacing it by a two-mark redirection with total cost ≥39. Use the potential argument below on the remaining single gaps and on each redirection (whose cost weight is 39−30=9).

For each remaining segment record its known source halving exponent a (2,4,6,8,10,12), or a wildcard for a higher exponent; retain the source x modulo 253=11·23 in the known case. There are six registers of 253 points plus the wildcard. Source exponents 14 and above give gap cost at least a+7≥21 from the four-step spacing. Thus every segment costing 13 through 20 has an exact source exponent in the register.

For each cheap word apply the fixed co-root congruence from the thirteen-move proof at mod 4096 with even roots and mod 81 with roots divisible by 3 (all cycle sites are ternary units; a marked source must be 2). The early mod-9 screen is exhaustive in the second exponent: c even gives 2^c precisely one of the three classes represented by c=2,4,6. For terminal exponents above the recorded range, the three classes mod 54, with dyadic power zero, are all covered by even representatives from 14 through 64; smaller exponents are checked individually.

On the still-legal channels, the square-root-square expression ((2^a+3)x+1)/2^a must be square at both mod 11 and mod 23. Transport the actual residue of x through the affine Collatz word before checking the next mark's square test. If the terminal exponent is wildcard, omit that terminal square test, giving an overgraph. Allow every possible transition at cost 21, regardless of residues, to cover all expensive segments. This graph has 1,519 states and 13,635 cheap edges (with multiplicity).

## Integer potential

The replay constructs an integer d with values between −6 and 0 such that for every cheap edge i→j of cost n we have d(j)−d(i)≤n−15. For all expensive edges the same holds since their cost is ≥21, and for the 12+successor redirections since their cost exceeds 30 by at least 9. Summing along a cyclic trace makes all d differences cancel. This argument needs only the inequalities independently replayed after computing d; it does not infer a real cycle from any local transition.

This generalizes the [mod-11 and mod-23 zero-surplus calculation](https://github.com/eliottcassidy2000/math/blob/55802681fbe08e095b27023907c202597d3ab7ae/research/collatz-square-exit-zero-surplus-blocks-99-over-7.md) from selected packets to one marked transition graph. The local method is the [signed excursion ledger](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/signed_excursion_packet_bank_cycle_decoder_20261211.md) with the roles reversed: feasibility is priced by a height assignment, and the assignment is checked edge by edge.

## Exact replay

```js
    function pw(e,m){let x=1;while(e-->0)x=2*x%m;return x;}
    function comp(n,k){if(!k)return n===0?[[]]:[];const z=[];
      for(let x=1;x<=n-k+1;x++)for(const q of comp(n-x,k-1))z.push([x,...q]);
      return z;}
    function local(a,w,c,m,step){
      const A=pw(a,m),C=pw(c,m);let J=0,Q=1,P=1;
      for(const b of w){J=(3*J+Q)%m;Q=Q*pw(b,m)%m;P=3*P%m;}
      const K=((P+J*(A+3))*(C+3)+Q*(A+3))%m;
      const V=Q*(A+3)*C%m,W=3*P*(C+3)%m;
      const S=new Set();
      for(let u=0;u<m;u+=step)S.add(V*u*u%m);
      for(let t=0;t<m;t+=step)if(S.has((K+W*t*t)%m))return true;
      return false;
    }

function graph(K,pr){
let M=pr.reduce((x,y)=>x*y,1);
const S=pr.map(p=>new Set(Array.from({length:p},(_,x)=>x*x%p)));
const ex=Array.from({length:Math.floor((K-8)/2)},(_,i)=>2*i+2), N=M*ex.length+1, E=[];
let mod=(v,p)=>(v%p+p)%p;function inv(x,p){let a=x,b=p,c=1,d=0;while(b){let q=Math.floor(a/b);[a,b,c,d]=[b,a-q*b,d,c-q*d];}if(a!==1)throw Error();return mod(c,p);}
const mark=ex.map(a=>{let R=pr.map(p=>[pw(a,p)+3,inv(pw(a,p),p)]);return Uint8Array.from({length:M},(_,x)=>pr.every((p,i)=>S[i].has(mod((x*R[i][0]+1)*R[i][1],p))));});
const ids=(a,x)=>(a/2-1)*M+x;
for(let n=13;n<K;n++)for(let g=4;g<=(n-1)/2;g++)for(let a=2;a<=n-2*g+1;a+=2)for(const w of comp(n-g-a,g-1))if(w.at(-1)&1){
 if(!local(a,w,2,9,3)&&!local(a,w,4,9,3)&&!local(a,w,6,9,3))continue;
 const valid=c=>local(a,w,c,81,3)&&local(a,w,c,4096,2);
 const low=ex.filter(valid); const hi=Array.from({length:32},(_,i)=>2+2*i).some(c=>c>ex.at(-1)&&valid(c));
 if(!hi&&!low.length)continue;
 let J=0,Q=1,F=1;for(let b of [a,...w]){J=(3*J+Q)%M;Q=Q*pw(b,M)%M;F=3*F%M;}
 const z=inv(Q,M);
 for(let x=0;x<M;x++)if(mark[a/2-1][x]){let y=mod((F*x+J)*z,M);for(let c of low)if(mark[c/2-1][y])E.push([ids(a,x),ids(c,y),n]);if(hi)E.push([ids(a,x),N-1,n]);}
}
return {E,N,K};
}
function check(G,p,q){
let {E,N,K}=G,d=new Int32Array(N);
for(let i=0;i<=N;i++){
 let changed=false;
 for(const [j,k,n] of E){const x=d[j]+q*n-p;if(x<d[k]){d[k]=x;changed=true;}}
 let mn=0;for(let j=0;j<N;j++)if(d[j]<mn)mn=d[j];
 const f=mn+q*K-p;for(let j=0;j<N;j++)if(d[j]>f){d[j]=f;changed=true;}
 if(!changed)return Array.from(d);
}
return null;
}
const G=graph(21,[11,23]), d=check(G,15,1);
if(!d||G.N!==1519||G.E.length!==13635||Math.min(...d)!==-6||
   Math.max(...d)!==0)throw Error("unexpected certificate");
for(const [i,j,n] of G.E)if(d[j]-d[i]>n-15)throw Error("cheap edge");
if(Math.max(...d)-Math.min(...d)>G.K-15)throw Error("reset edge");

```
