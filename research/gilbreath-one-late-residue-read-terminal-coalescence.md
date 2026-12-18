# One late residue read beats an online read at each ambiguous fold

Starting from the supplied residue of the last label (row zero), **one more residue read** certifies exact coalescence for every leading prime prefix from 13 through one million, provided the replacement is at least the penultimate prime. This holds independently at moduli **3 and 8**. The replay covers 78,493 endpoints. The latest chosen row is 81 at prime 638147 modulo 3, and 79 at prime 841541 modulo 8. This is a finite, single-label theorem and does not independently certify the actual apex.

The difference from the [sparse online observer](https://github.com/eliottcassidy2000/abstract-structures/blob/29236baef02758fb05249612cfa47cb5561dfdc3/abstract-concepts/gilbreath-terminal-alias-sparse-mod8-read-bank.md) is that we do not insist on preserving the full observer's state at every intermediate fold. Keep all candidates without reading anything. At each row, ask whether the true output residue there, by itself, selects exactly one integer. If it does, the named moving entry has coalesced; all later entries agree automatically.

## Exact state and read budget

Before reading anything, represent the candidates as a finite union of progression intervals of step M, allowing infinity as an upper endpoint. For every interval, split at the next driver b, translate the right branch by −b, and reflect the left branch. Merge overlapping or touching intervals in each residue class. Induction proves this retains exactly all candidates, not a convex hull. At a candidate read row, retain that row's matching residue; it suffices to test whether it is one singleton. This test need not use any earlier row readings. The lower bound of one paid read is sharp: with no reads, sufficiently large input labels follow only translating branches and leave an unbounded progression of possible apices.

For example at p=31469 and M=8, with the initial congruence given, the entire unobserved state at row 50 is {0,8,16,...}. Driver 2 takes it to {2} ∪ {6,14,22,...}. The true residue is 2 at row 51, forcing the exact value 2. Thus one read replaces eight for this endpoint even though the online policies had the same last read index.

For arbitrary integer replacements, the first-fold reflection requires adding the second canonical congruence class 2q−p modulo M, where q is the penultimate prime. Omitting it would silently assume an extra first gate read. At M=3, through one million, 78490 of 78493 endpoints collapse with a single paid read in this larger domain. The latest chosen row is 85 at 841541. The three exceptions are 17, 23 and 47. They truly need two mod-3 output reads for apex certification: for each possible single row, a wrong-apex label matches that row. To check the claim exhaust these three small prefixes using absolute inputs up to one whole modulus beyond the sum of all drivers; further labels have the same residue traces as a tail representative and their apex is already wrong. The pairs of rows (1,5), (1,7), (1,5), respectively, suffice.

## Streaming check
```js
function run(N,M,cap,negative=false){
const P=[],s=new Uint8Array(N+1).fill(1);s[0]=s[1]=0;for(let j=2;j<=N;j++)if(s[j]){P.push(j);for(let i=j*j;i<=N;i+=j)s[i]=0;}
const md=x=>(x%M+M)%M;let D=[2],latest=[0],yes=0,no=[];
for(let i=1;i<P.length;i++){const p=P[i],q=P[i-1];let t=p,f=0;const DS=[p];let A=[[p-M*Math.floor((p-q)/M),Infinity]]; if(negative)A.push([q+md(q-p),Infinity]);
for(let j=0;j<D.length;j++){let b=D[j];t=Math.abs(t-b);DS.push(t);if(f||p<13)continue;
 let z=[];for(const[l,h]of A){const a=Math.max(l,b+md(l-b)),c=Math.min(h,b-md(b-l));if(a<=h)z.push([a-b,h-b]);if(c>=l)z.push([b-c,b-l]);}
 z.sort((a,b)=>md(a[0])-md(b[0])||a[0]-b[0]);A=[];for(const[l,h]of z){const e=A.at(-1);if(e&&md(e[0])===md(l)&&l<=e[1]+M)e[1]=Math.max(e[1],h);else A.push([l,h]);}
 const L=A.filter(a=>md(a[0])===md(t));if(L.length===1&&L[0][0]===L[0][1])f=j+1;
}if(p>=13){if(f){yes++;if(f>latest[0])latest=[f,p];}else no.push(p);}D=DS.slice(0,cap);}
return {N,M,yes,fail:no.length,first:no.slice(0,15),latest};
}
console.log(run(1000000,3,195),run(1000000,8,195));
console.log(run(1000000,3,195,true));
```
The stream stores only the initial driver rows, since tested coalescence occurs before the truncation. This is exact observation of one fixed-coordinate diagonal, not a prime-density assumption.
