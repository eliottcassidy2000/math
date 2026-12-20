# Four masks share an actual prime key at the globally sharp span 90

**Exact for consecutive primes.** The global minimum span for four distinct depth-seven second-carry masks over one matching mod-16 word and lower ledger is **90**. All four windows below have exactly the same integer half-gap apex, **1**. This closes the attainment half of [Erdős's wheel theorem](https://github.com/eliottcassidy2000/math/blob/49c6f3222eab5c5ab69ab4e644e546642b4dfbc4/research/erdos-gilbreath-four-mask-sharp-admissible-span90.md), whose lower bound excludes smaller spans for every prime start.

| Carry mask | Start | All prime offsets | L | (S0,S1,S2) |
|---:|---:|---|---:|---|
| 1 | 36896346247 | 0, 4, 22, 24, 46, 54, 76, 82, 90 | 499 | (-1, -54, -35) |
| 2 | 45524762407 | 0, 4, 22, 40, 46, 54, 60, 66, 90 | -109 | (79, -10, -1) |
| 4 | 6517609207 | 0, 4, 6, 40, 46, 54, 76, 82, 90 | -173 | (247, -70, -5) |
| 7 | 6636407287 | 0, 4, 6, 24, 46, 54, 60, 66, 90 | 115 | (47, 30, -41) |

The common prime residue word is (7,11,13,15,5,13,3,9,1), and the common lower residues (L mod 16, S0 mod 8, S1 mod 4) are (3,7,2). The four masks 1,2,4,7 are the odd-weight affine plane. Thus even observing the exact integer output does not reveal the full second-carry register on this actual consecutive-prime fiber. Unlike the [eight-mask admissible construction](https://github.com/eliottcassidy2000/abstract-structures/blob/fbb4855f0b2f66b79f6dde6169988addcf550341/abstract-concepts/gilbreath-full-admissible-second-carry-fiber.md), no prime-tuple conjecture is needed for these four masks.

A targeted search took the second of Erdős's two admissible same-apex banks and sought all four translated shapes with starts equal to 7 mod 16. Small-prime filtering and a probable-prime prefilter were used only to find candidates. The final replay below verifies every odd site in each closed interval by trial division; every even site is composite. The sample range plays no role in optimality.

```js
function F(A){const row=A.slice(1).map((v,j)=>(v-A[j])/2);const L=row.reduce((s,x,i)=>s+x*[-1,7,-21,35,-35,21,-7,1][i],0);const S=[0,0,0],Q=[];for(let n=6;n>=0;n--)for(let j=0,c=1;j<=n;j++){let d=row[j+1]-row[j],k=c,v=0;row[j]=Math.abs(d);while(k%2===0){k/=2;v++}const a=Math.max(0,-d);S[v]+=(-1)**(n-j)*k*a;if(v===2)Q.push(a);c=c*(n-j)/(j+1);}return [L,S,Q.reduce((x,v,i)=>x+((v&1)<<i),0),row[0]]}
const V=[[36896346247,[0,4,22,24,46,54,76,82,90],[499,[-1,-54,-35],1,1]],[45524762407,[0,4,22,40,46,54,60,66,90],[-109,[79,-10,-1],2,1]],[6517609207,[0,4,6,40,46,54,76,82,90],[-173,[247,-70,-5],4,1]],[6636407287,[0,4,6,24,46,54,60,66,90],[115,[47,30,-41],7,1]]];
const prime=n=>{
 if(n===2)return true;
 if(n<2||n%2===0)return false;
 for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;
 return true;
};
for(const [p,A,want] of V){
 const found=Array.from({length:46},(_,i)=>2*i).filter(j=>prime(p+j));
 if(found.join()!==A.join())throw Error('consecutive primes');
 const score=F(A);
 if(JSON.stringify(score)!==JSON.stringify(want)||score[3]!==1)throw Error('ledger');
 const [L,S,m]=score;
 if([L&15,S[0]&7,S[1]&3].join()!=='3,7,2')throw Error('lower key');
 if(A.map(x=>(p+x)%16).join()!=='7,11,13,15,5,13,3,9,1')throw Error('prime-mark key');
}
if(V.map(([p,A,want])=>want[2]).join()!=='1,2,4,7')throw Error('masks');
```

This is a statement about interior consecutive-prime windows, not the prime-2 wall or an unconditional eight-mask fiber.
