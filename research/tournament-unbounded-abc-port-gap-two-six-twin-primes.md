# Unbounded independent twin-count contacts from a three-letter profile grammar, with a certified six-port prime pair

**Proved.** This extends the finite physical single-arc contact at six independent ports to an exact regular family with arbitrarily many physical inflation sites, full exponential rank at every length, and infinitely many lengths passing the mod-3 twin test. It does not prove infinitely many twin primes.

## 1. Physical construction and exact signed run ledger

The five ordinary vertices are ordered as the original labels (0,2,3,6,7). In their new labels 0,…,4 the high core adjacency is
```
0 0 1 0 1
1 0 0 0 0
0 1 0 0 1
1 1 1 0 0
0 1 0 1 0
```
The low board reverses only {1,2}. Adjoin a transitive marked word of length m=2+2r (r≥1), with exterior profiles
```
A=30, B=22, C=24   (5-bit mask, bit j means ordinary j→port)
word A B (A C)^r.
```
The high and low ordinary cores are strong. Every port has at least one incoming and one outgoing ordinary contact, so the two ambient boards remain strong, including after arbitrary nonempty tournament fibers are substituted. The marked ports are all physically nontwin: adjacent ports differ in exterior profile and nonadjacent ports are separated by an intervening marked vertex. The full base board is twin-free as well: the first six-port check is literal; ordinary pairs are separated already on the four-port base, and cross pairs can be checked by each ordinary bit pattern. Ordinary 0 has all bits zero (only the last port could match it on all other ports, but ordinary contacts differ); ordinary 4 has all bits one (only the first port could match, but ordinary contacts differ). Ordinary 1,2 have bits A=B=1,C=0, with repeated descents for r≥2, so do not match the transitive order of a port after removing a single coordinate (for r=2 there are two descents at disjoint positions). Ordinary 3 has A=C=1,B=0, so only the first two ports could match, and those are already tested in the four-port board. The finite r=1 case is checked directly below.

For an ordinary order containing the flipped pair consecutively, the signed Hamilton difference comes only from the special gap being empty. Contract the pair as a domino. For every other gap, let G_LR be the polynomial of *nonempty* increasing marked subsequences, where the first letter must belong to mask L and the last to R (3 bits A,B,C). A selected subsequence contributes the product of its named port variables. Empty is included separately iff the ordinary contact permits it; both end gaps allow empty. Enumerate the 48 ordinary domino orders, expanding these at most five gap factors. The resulting **entire signed formal polynomial**, before requiring all ports present, is
```
Δ/2 = 1 − G32 − G32 G57 + G72 + G54 + G54 G72.
```
Digits in a G subscript are the two masks (e.g. 3=AB, 2=B, 5=AC, 7=ABC, 4=C). This is checked by the short grouped-gap expansion in the replay, independent of marked length.

For the word AB(AC)^r, B occurs exactly once and only A precedes it, hence G72=G32. Thus Δ/2=1+G54−G32(G57−G54). The latter product cannot contain the final C: both subsequences end in A or B. Taking only monomials that use *every* marked port, G54 contains exactly the full word, once. Therefore the signed run ledger is exactly 2 times the all-one run vector. Replacing each port by a nonempty tournament X_j weights a q-run by its ordered q-path-cover count; the signed ledger proves
```
H(high)−H(low)=2∏ H(X_j)
```
for every such substitution. In particular every tuple of positive transitive sizes has gap two. This is an all-length proof, not extrapolation of the six-port census. The signed identity actually works for AB followed by any A/C word ending C; the alternating choice enforces physical distinction.

## 2. Full exponential rank for every r

For positive transitive sizes s_j, the marked q-run weight is q! S(s_j,q), with S a Stirling number of the second kind. Its distinct exponential bases 1,…,q have coefficients (−1)^(q−k) binom(q,k). Consequently H is a finite multivariate exponential polynomial. Number the positions from 0 to 2r+1. The coefficients of the pure base-2 exponent (base 2 at that one position, 1 at every other position) are respectively
```
position 0: −(8r²+44r+12)
position 1: −(8r²+14r+3)
position 2: −(50r−1)
positions 3 through 2r: −(30r+31)
position 2r+1: −(110r+21).
```
All strictly negative. Thus exponent support spans the full m-dimensional coordinate space: any real translation fixing the polynomial identically must fix every pure axis, and hence is zero. Linear independence of distinct real multivariate exponentials follows by restricting to a generic straight line. Physical nontwin status and noncollapse of the count are both proved, not conflated.

**All-length certificate.** Expanding the positive ordinary-order ledger as products of nonempty gap polynomials gives 101 nonconstant terms plus the constant. For each term use a ternary state per gap: empty, started with forbidden final contact, started with allowed final contact. A new port appears in some nonempty subset of eligible gaps; starting requires left contact, and its right contact updates the ternary state. At base 1 a subset of q gaps has signed weight (−1)^(q−1)q; at base 2 it has (−1)^(q−2)binom(q,2). Terminal state requires all gaps started with allowed final contact. Denote the base-1 transitions by M_A,M_B,M_C and Q=M_C M_A; v is the initial vector after AB and ℓ the terminal row. For every one of the 101 terms, exact integer arithmetic verifies
```
(Q−I)^3 Q v=0,   ℓ Q (Q−I)^3=0.
```
There are 202 checks, with minimal orders 0:2, 1:72, 2:108, 3:20. Hence prefix Q^j v and suffix ℓ Q^s are polynomial in j,s of degree≤2 once their exponents are≥1. The pure-axis coefficient inside the j-th pair is a bilinear product of these two vectors and the fixed one-pair operator with the appropriate marked base-2 replacement. It is of bidegree≤(2,2) on j,s≥1 (r=j+s+1); the j=0 and s=0 boundaries are univariate polynomial, including their intersection. Checking all j,s∈{0,1,2,3} covers the interior grid and these boundaries, so r≤7 suffices. First and second axes use just the terminal polynomial for r≥1; checking r=1,2,3 suffices. The independent exact axis replay for r=1…8 agrees with all displayed formulas.

## 3. Unbounded mod-three admissible lengths

When all ports have singleton sizes, a transition selects exactly one gap with weight 1. Reduce the same finite gap states modulo 3. Terms with ordinary coefficient 0 modulo 3 can be discarded. The 91 remaining group vectors have preperiod ≤1 and period in {1,3,9} under one AC pair after AB; the exact finite-state repeat is checked by comparing the entire vector, not just its output. The combined output for the high count has preperiod one and period 9, with values
```
r=0: 1;
r=1…9: 2,1,1,2,1,1,2,1,1  (then repeats).
```
Thus for every r≥1 with r≡0 or 2 (mod 3) the all-singleton high count is 1 mod 3 and the low count is 2 mod 3. Infinitely many independent-rank lengths therefore pass the actual mod-3 arithmetic test, not merely the structural gap condition. This does not show admissibility at all larger primes or infinite actual twin primes.

## 4. Six-port certified actual twins

For r=2 the normalized order-11 high/low masks in lexicographic upper-triangle bit order (bit1 points forward) are
```
36028796263129098 / 36028796263130122
```
They differ only at {1,2}. Their full high run ledger has 6000 positive vectors; after Stirling expansion 638 nonzero exponent terms. The six pure coefficients are −132,−63,−99,−91,−91,−241; 28 of 64 parity rows pass the mod-three twin test. With all six sizes >1, choose (2,2,2,2,3,3). This is a **strong order-19 pair with Hamilton path counts 2,516,715,557 and 2,516,715,559**. Independently expand both literal adjacency matrices, compute exact subset Hamilton DP and trial divide both counts through their respective square roots. Both pass. This gives six genuinely independent transitive inputs and actual twin-prime counts, not simply a large arithmetic rail with spectator ports.

## 5. Standalone replay

The source below implements the ordinary-gap expansion, signed identity, exact pure coefficient and recurrence checks, mod-three state cycle certificate, and literal expanded subset-DP prime test. No external library is needed. All cross-checks are independent of fitting a scalar count.

```javascript
function board(n,mask){mask=BigInt(mask);let B=Array.from({length:n},()=>Array(n).fill(0)),k=0n;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){B[i][j]=Number((mask>>k++)&1n);B[j][i]=1-B[i][j]}return B}
function perm(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[x,...p]))}
let CORE0=board(10,"31886789314628"),ids=[0,2,3,6,7],CORE=ids.map(i=>ids.map(j=>CORE0[i][j]));let types=[30,22,24],portword=[30,22,30,24,30,24];
function group(core,types,signed){let b=core.length,M=new Map;for(let P of perm(core.map((_,i)=>i))){let i=P.indexOf(1),j=P.indexOf(2);if(signed&&Math.abs(i-j)!==1)continue;let skip=Math.max(i,j),sign=signed?(core[P[skip-1]][P[skip]]?1:-1):1;let gaps=[];for(let k=0;k<=b;k++){if(signed&&k===skip)continue;let l=k?P[k-1]:-1,r=k<b?P[k]:-1,e=k===0||k===b||core[l][r];let L=types.reduce((s,p,i)=>s+((l===-1||((p>>l)&1))?1<<i:0),0),R=types.reduce((s,p,i)=>s+((r===-1||!((p>>r)&1))?1<<i:0),0);gaps.push([L,R,e?1:0].join(''));}let key=gaps.sort().join(',');M.set(key,(M.get(key)||0)+sign)}return [...M].filter(([k,v])=>v)}
function ledger(core,ps,signed){let types=[...new Set(ps)],groups=group(core,types,signed),m=ps.length,pcs=ps.map(p=>types.indexOf(p)),sub=[];for(let z=1;z<(1<<m);z++){let a=[],code=0;for(let j=0;j<m;j++)if((z>>j)&1){a.push(j);code+=8**j}sub.push([code,pcs[a[0]],pcs[a[a.length-1]]])}let cache=new Map;function gap(t){if(cache.has(t))return cache.get(t);let [l,r,e]=t.split('').map(Number),a=e?[0]:[];for(let [code,i,j] of sub)if((l>>i&1)&&(r>>j&1))a.push(code);cache.set(t,a);return a}let out=new Map;for(let [key,c] of groups){let a=new Map([[0,1]]),g=key.split(',').map(gap).sort((x,y)=>x.length-y.length);for(let G of g){let next=new Map;for(let [z,v] of a)for(let w of G)next.set(z+w,(next.get(z+w)||0)+v);a=next;if(!a.size)break}for(let [z,v] of a){let ok=true;for(let j=0;j<m;j++)if(Math.floor(z/8**j)%8===0){ok=false;break}if(ok)out.set(z,(out.get(z)||0)+c*v)}}return [...out].filter(([k,v])=>v)}
function build(core,ps){let b=core.length,n=b+ps.length,B=Array.from({length:n},()=>Array(n).fill(0));for(let i=0;i<b;i++)for(let j=0;j<b;j++)B[i][j]=core[i][j];for(let i=0;i<ps.length;i++){for(let j=0;j<b;j++){B[j][b+i]=(ps[i]>>j)&1;B[b+i][j]=1-B[j][b+i]}for(let j=0;j<i;j++)B[b+j][b+i]=1}return B}
function mask(B){let z=0n,k=0n;for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++){if(B[i][j])z|=1n<<k;k++}return z.toString()}
function strong(B){for(let rev of [false,true]){let S=new Set([0]);for(let x of S)for(let j=0;j<B.length;j++)if((rev?B[j][x]:B[x][j])===1)S.add(j);if(S.size!==B.length)return false}return true}
function twins(B){for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++)if(B[i].every((x,k)=>k===i||k===j||x===B[j][k]))return true;return false}
function simplify(core,types,signed){let map=new Map;for(let [g,c] of group(core,types,signed)){let rows=[[]];for(let t of g.split(',')){let [L,R,e]=t.split('').map(Number),next=[];for(let a of rows){if(e)next.push(a);if(L&&R)next.push([...a,t.slice(0,2)])}rows=next;}for(let a of rows){let k=a.sort().join(',');map.set(k,(map.get(k)||0)+c)}}return [...map].filter(([k,v])=>v)}
function choose(n,k){let r=1;for(let i=1;i<=k;i++)r=r*(n-i+1)/i;return r}
function transform(L,m){let a=new Map(L);for(let j=0;j<m;j++){let base=8**j,b=new Map;for(let [z,v] of a){let q=Math.floor(z/base)%8;for(let k=1;k<=q;k++){let key=z+(k-q)*base,r=(b.get(key)||0)+v*((q-k)%2?-1:1)*choose(q,k);if(!Number.isSafeInteger(r))throw Error('unsafe');b.set(key,r)}}a=new Map([...b].filter(([k,v])=>v))}return [...a]}
function evalPoly(P,s,mod=0n){let m=s.length,powers=s.map(n=>Array.from({length:7},(_,k)=>mod?BigInt(k)**BigInt(n)%mod:BigInt(k)**BigInt(n)));let ans=0n;for(let [z,v] of P){let x=BigInt(v);for(let j=0;j<m;j++){x*=powers[j][Math.floor(z/8**j)%8];if(mod)x%=mod;}ans+=x;if(mod)ans%=mod}return mod?(ans+mod)%mod:ans}
function prime(n){if(n<2n)return false;for(let p of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n]){if(n===p)return true;if(n%p===0n)return false}let d=n-1n,s=0;while(!(d&1n)){s++;d>>=1n}function pow(a,d){let r=1n;while(d){if(d&1n)r=r*a%n;a=a*a%n;d>>=1n}return r}for(let a of [2n,325n,9375n,28178n,450775n,9780504n,1795265022n]){a%=n;if(!a)continue;let x=pow(a,d);if(x===1n||x===n-1n)continue;let ok=false;for(let r=1;r<s;r++){x=x*x%n;if(x===n-1n){ok=true;break}}if(!ok)return false}return true}

function expand(core,ps,sizes){let B=build(core,ps),labels=[0,1,2,3,4];for(let j=0;j<sizes.length;j++)for(let k=0;k<sizes[j];k++)labels.push(5+j);return labels.map((x,i)=>labels.map((y,j)=>x===y?+(i<j):B[x][y]))}
function Hdp(B){let n=B.length,N=1<<n,A=new Float64Array(N*n),out=B.map(r=>r.reduce((m,x,j)=>m|(x<<j),0));for(let j=0;j<n;j++)A[(1<<j)*n+j]=1;for(let m=1;m<N;m++)for(let bits=m;bits;bits&=bits-1){let j=31-Math.clz32(bits&-bits),v=A[m*n+j];if(v)for(let todo=out[j]&~m;todo;todo&=todo-1){let bit=todo&-todo,k=31-Math.clz32(bit),at=(m|bit)*n+k;A[at]+=v;if(!Number.isSafeInteger(A[at]))throw Error('DP exceeds exact safe integer')}}let H=0;for(let j=0;j<n;j++)H+=A[(N-1)*n+j];if(!Number.isSafeInteger(H))throw Error('H unsafe');return H}
function trial(n){if(n<2||n%2===0)return n===2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true}

function axisCoeffs(core,types,ps){let groups=simplify(core,types,false),out=Array(ps.length).fill(0n);for(let [key,c] of groups){if(!key)continue;let G=key.split(',').map(g=>g.split('').map(Number)),g=G.length,N=3**g,states=Array.from({length:N},(_,s)=>Array.from({length:g},(_,j)=>Math.floor(s/3**j)%3)),trans=types.map((_,p)=>states.map((S,s)=>{let elig=0;for(let j=0;j<g;j++)if(S[j]||(G[j][0]>>p&1))elig|=1<<j;let row=[];for(let m=elig;m;m=(m-1)&elig){let d=s,q=0;for(let j=0;j<g;j++)if(m>>j&1){q++;d+=((G[j][1]>>p&1?2:1)-S[j])*3**j}row.push([d,BigInt((q%2?1:-1)*q),BigInt(q<2?0:(q%2?-1:1)*q*(q-1)/2)])}return row}));let F=[Array(N).fill(0n)],R=Array(ps.length+1);F[0][0]=1n;for(let p of ps){let a=F[F.length-1],z=Array(N).fill(0n);for(let s=0;s<N;s++)if(a[s])for(let [d,w] of trans[p][s])z[d]+=a[s]*w;F.push(z)}R[ps.length]=Array(N).fill(0n);R[ps.length][N-1]=1n;for(let i=ps.length-1;i>=0;i--){let z=R[i+1],a=Array(N).fill(0n),V=F[i],v=0n;for(let s=0;s<N;s++)for(let [d,w,w2] of trans[ps[i]][s])if(z[d]){a[s]+=z[d]*w;if(V[s]&&w2)v+=V[s]*z[d]*w2}R[i]=a;out[i]+=BigInt(c)*v}}return out.map(String)}

function recurrenceAudit(core,types){let groups=simplify(core,types,false),rows=[],max=0;for(let [key,c] of groups){if(!key)continue;let G=key.split(',').map(g=>g.split('').map(Number)),g=G.length,N=3**g,states=Array.from({length:N},(_,s)=>Array.from({length:g},(_,j)=>Math.floor(s/3**j)%3)),T=types.map((_,p)=>states.map((S,s)=>{let elig=0;for(let j=0;j<g;j++)if(S[j]||(G[j][0]>>p&1))elig|=1<<j;let row=[];for(let m=elig;m;m=(m-1)&elig){let d=s,q=0;for(let j=0;j<g;j++)if(m>>j&1){q++;d+=((G[j][1]>>p&1?2:1)-S[j])*3**j}row.push([d,BigInt((q%2?1:-1)*q)])}return row}));function step(a,p,rev=false){let z=Array(N).fill(0n);for(let s=0;s<N;s++)for(let [d,w] of T[p][s])if(rev){if(a[d])z[s]+=a[d]*w}else if(a[s])z[d]+=a[s]*w;return z}for(let rev of [false,true]){let a=Array(N).fill(0n);if(rev)a[N-1]=1n;else{a[0]=1n;a=step(step(a,0),1)}let Q=a=>rev?step(step(a,2,true),0,true):step(step(a,0),2);a=Q(a);let k=0;while(a.some(x=>x!==0n)&&k<8){let z=Q(a);a=z.map((x,j)=>x-a[j]);k++}if(a.some(x=>x!==0n))throw Error('no unipotent');max=Math.max(max,k);rows.push([key,rev,k])}}return {checks:rows.length,max,counts:rows.reduce((h,[k,r,v])=>(h[v]=(h[v]||0)+1,h),{})}}
function mod3Cycles(core,types){let groups=simplify(core,types,false),cycles=[];for(let [key,c] of groups){if(!key||c%3===0)continue;let G=key.split(',').map(g=>g.split('').map(Number)),g=G.length,N=3**g,states=Array.from({length:N},(_,s)=>Array.from({length:g},(_,j)=>Math.floor(s/3**j)%3));let a=new Uint8Array(N);a[0]=1;function step(a,p){let out=new Uint8Array(N);for(let i=0;i<N;i++)if(a[i])for(let j=0;j<g;j++){let st=states[i][j];if(!st&&!(G[j][0]>>p&1))continue;let d=i+( (G[j][1]>>p&1?2:1)-st)*3**j;out[d]=(out[d]+a[i])%3}return out}a=step(step(a,0),1);let seen=new Map,values=[],mu=0,period=0;for(let r=0;r<10000;r++){let k=a.join('');if(seen.has(k)){mu=seen.get(k);period=r-mu;break}seen.set(k,r);values.push(a[N-1]);a=step(step(a,0),2)}if(!period)throw Error('long');cycles.push({key,c,mu,period,values})}return cycles}
function gcd(a,b){return b?gcd(b,a%b):a}
function sequence(cyc){let mu=Math.max(...cyc.map(x=>x.mu)),per=cyc.reduce((z,x)=>z*x.period/gcd(z,x.period),1);let values=[];if(per>100000)throw Error('period');for(let r=0;r<mu+per;r++)values.push(cyc.reduce((s,x)=>s+x.c*x.values[r<x.values.length?r:x.mu+(r-x.mu)%x.period],0)%3);return {mu,per,values,cycle:values.slice(mu)}}

console.log({core:CORE, signed:simplify(CORE,types,true), fourStrong:strong(build(CORE,[30,22,30,24])),fourTwins:twins(build(CORE,[30,22,30,24]))});
console.log(recurrenceAudit(CORE,types));
for(let r=1;r<=8;r++){let ps=[0,1];for(let j=0;j<r;j++)ps.push(0,2);let a=axisCoeffs(CORE,types,ps);if(!a.every((x,i)=>BigInt(x)===BigInt(-(i===0?8*r*r+44*r+12:i===1?8*r*r+14*r+3:i===2?50*r-1:i===a.length-1?110*r+21:30*r+31))))throw Error('axis formula');console.log({r,axes:a})}
console.log(sequence(mod3Cycles(CORE,types)));
{let L=ledger(CORE,portword,false),P=transform(L,6);console.log({positive:L.length,expanded:P.length,signed:ledger(CORE,portword,true)});let parity=0;for(let i=0;i<64;i++)if(evalPoly(P,Array.from({length:6},(_,j)=>1+((i>>j)&1)),3n)===1n)parity++;console.log({parity});
let D=expand(CORE,portword,[2,2,2,2,3,3]),E=D.map(r=>r.slice());E[1][2]^=1;E[2][1]^=1;let H=Hdp(D),h=Hdp(E);console.log({n:D.length,H,h,primes:trial(H)&&trial(h),strong:strong(D)&&strong(E)});
}
```

Archive bridges: [universal positive completion tax](https://github.com/eliottcassidy2000/math/blob/dfab5d0e7517e9d3114f5345c1d9ddc934cd612d/01-canon/theorems/THM-5090-universal-induced-odd-cycle-carriers-and-positive-completion-tax.md) and [one-feedback density ceiling](https://github.com/eliottcassidy2000/math/blob/32bcc21b52cd6e93f1fb13bdd282053fa372de0b/research/chan-pak-single-feedback-vertex-distinct-density-ceiling.md) keep actual run constraints separate from scalar counts. [Named deck exact components](https://github.com/eliottcassidy2000/math/commit/4eb8d1118a4572b533f720a54b743165963ab230) separates physical moves from quotient information. Here the marked profile word is a finite grammar, and coefficient equality is certified before interpreting prime outputs. No unrestricted Chan–Pak, Gilbreath, or ordinary Collatz claim.