# A wheel through prime 17 excludes the Mersenne cold band through 3M+1

**Scope correction (2026-12-15):** The [archived reverse-Lucas argument](https://github.com/eliottcassidy2000/abstract-structures/blob/cb665889ef48a52ff4f7cfe0b37ea9323e381e55/cards/marked-ray-escape/gilbreath-two-unit-mersenne-reverse-word.md#unconditional-exclusion-of-every-odd-two-unit-first-failure) already excludes every anchored odd two-unit route without a cap. The wheel bounds below are valid constraints on *unanchored* residue bands; the capped wall implication is subsumed and there is no open uncapped case in that exact anchored lane.

**Scope.** Use actual consecutive odd primes and their positive half-gaps. A *first* normalized prime-3 wall failure of height M−1, M=2^k≥4, with a physical larger-parent route from top height M+1 must have **a half-gap ≥4M+1 inside the newest marked support**. This closes one capped lane and does not rule out the uncapped lane or other first failures, so it is not a proof of Gilbreath.

## What the wheel certifies

Use the [two-unit terminal-band reduction](https://github.com/eliottcassidy2000/each-problem/blob/2e52a07e74ece44f67c7c436ca86e615ff5ed6de/gilbreath/mersenne-two-unit-terminal-band-fifteen-wheel.md). If the last prior height-one wall cell is at depth s, the newest marked support has L=s+1 half-gaps, each 1 mod M, including the given origin M+1 (for s=0 use the direct archived first-mismatch exclusion). The last skipped sibling need not be in this support.

For a positive cutoff T, write g=1+Mt with 0≤t≤T. On reduced residues u modulo Q a transition is
```
u → u+2(1+Mt) mod Q.
```
Only retain edges whose endpoints are both reduced residues. Every consecutive-prime block beyond the largest prime factor of Q projects to this graph. In fact consecutiveness is not needed for this projection, although it is needed for the anchored wall deduction. Verify each phase M modulo Q once, along the successive powers of two. Kahn's topological traversal checks acyclicity and gives the exact longest path by taking one more than the greatest predecessor depth. The phase space and the following maxima are exact integers, not a random primality model:
```
quotient cap T    Q        phase count    maximum edges  exponent attaining it
2                 15015    60             121            k ≡ 18 mod 60
3                 255255   120            604            k ≡ 69 mod 120
```
All graphs in both rows are acyclic. The moduli are 3·5·7·11·13 and that product times 17. These bounds are sharp within their respective wheels. This is complementary to the [eleven-wheel zero-slack bounds](https://github.com/eliottcassidy2000/math/blob/b0bcb0f8bdb96c4501c7c436ca86e615ff5ed6de/research/gilbreath-terminal-band-eleven-wheel-strict-slack.md), which price a weighted quotient sum without assuming a cap.

Consequently every uncapped residue-1 block of length L contributes at least floor(max(0,L−5)/122) half-gaps ≥3M+1 and at least floor(max(0,L−6)/605) half-gaps ≥4M+1. Count disjoint windows after removing at most five or six leading gap edges whose lower endpoint is a prime dividing the respective wheel; all other starts are beyond its largest prime. These linear counts apply even if individual large half-gaps are enormous.

## Close the capped lane at the actual wall

If the marked band has no ≥4M+1 half-gap, all its quotients obey T=3. Thus L≤604+6=610, including primes at the start. Take P as the least dyadic power ≥L; hence P≤1024. If d denotes the depth of the first failure, either d<P or the [terminal-collar rule](https://github.com/eliottcassidy2000/abstract-structures/blob/cb665889ef48a52ff4f7cfe0b37ea9323e381e55/cards/marked-ray-escape/gilbreath-first-failure-terminal-collar.md) gives d=P+j(P): M−1 is odd, and j(P) is the first mismatch of the actual top half-gap parity tape with its shift by P. The eleven values for shifts 1,2,4,…,1024 are
```
1,0,0,6,1,2,2,1,1,3,0.
```
So d≤1024. A literal integer absolute-difference replay then excludes all heights >1 through depth 1024 on the normalized prime-3 wall. The verified prime prefix removes the cap hypothesis in the conclusion **that any failure in this specified two-unit lane has a marked half-gap ≥4M+1**, not in the sense of excluding that remaining uncapped possibility. The analogous 13-wheel span puts the cap t≤2 below depth 129.

## One more unit in 43 exponent phases

The same wheel with cap T=4 is acyclic in exactly 43 of the 120 power-of-two phases. The longest path among those acyclic phases has 7,435 edges. There, an assumed cap g≤4M+1 would give L≤7441 after the first six excluded edges. Thus P≤8192, and the extended actual-prime replay gives d≤8194 and no first failure there. In those 43 phases the marked band therefore contains a half-gap at least **5M+1**. No claim for T=4 is made in the other 77 phases, which have cyclic wheel witnesses. The list is obtained by selecting rows with zero residual vertices in the same topological calculation below.

## Replay

```js
function runs(Q,T) {
const ok=new Uint8Array(Q).fill(1);ok[0]=0;let q=Q;for(let p=2;p<=q;p++)if(q%p===0){for(let i=0;i<Q;i+=p)ok[i]=0;while(q%p===0)q/=p;}
const A=[];for(let i=1;i<Q;i++)if(ok[i])A.push(i);
const row=[];let M=1,k=0;do{const step=Array.from({length:T+1},(_,t)=>(2+2*M*t)%Q);
const deg=new Uint16Array(Q),D=new Uint16Array(Q),queue=[];
for(const u of A)for(const d of step){const v=(u+d)%Q;if(ok[v])deg[v]++;}
for(const u of A)if(!deg[u])queue.push(u);
let best=0;
for(let i=0;i<queue.length;i++){const u=queue[i];for(const d of step){const v=(u+d)%Q;if(ok[v]){D[v]=Math.max(D[v],D[u]+1);best=Math.max(best,D[v]);if(!--deg[v])queue.push(v);}}}
row.push([k++,M,A.length-queue.length,best]);M=2*M%Q;
}while(M!==1);return row;
}
for (const [Q,T,B,phases,k] of [[15015,2,121,60,18],[255255,3,604,120,69]]) {
  const rows=runs(Q,T);
  if(rows.length!==phases || rows.some(r=>r[2]!==0) ||
     Math.max(...rows.map(r=>r[3]))!==B || rows[k][3]!==B) throw Error('wheel');
}
const calc = function calc(){
const L=250000,c=new Uint8Array(L),p=[];for(let i=2;i<L;i++)if(!c[i]){if(i>2)p.push(i);for(let j=i*i;j<L;j+=i)c[j]=1;}
const a=p.slice(1).map((x,i)=>(x-p[i])/2),out=[];
for(let j=0;j<=13;j++){const P=2**j,idx=a.findIndex((v,i)=>i+P<a.length&&v%2!==a[i+P]%2);out.push([P,idx,p[idx],p[idx+P]])}
let b=a.slice(0,8200),wall=[];while(b.length){wall.push(b[0]);b=b.slice(1).map((v,i)=>Math.abs(b[i]-v));}return {out,max:Math.max(...wall),pref:wall.slice(0,20)}};
const fourth=runs(255255,4).filter(r=>r[2]===0);
if(fourth.length!==43 || Math.max(...fourth.map(r=>r[3]))!==7435) throw Error('fourth');
const c=calc();
if(c.max!==1 || c.out.map(x=>x[1]).join(',')!=='1,0,0,6,1,2,2,1,1,3,0,0,1,2')
  throw Error('wall');
```
