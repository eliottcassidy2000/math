# The sharp cap-four through cap-nine staircase for actual prime runs

For consecutive odd primes and starts at most 10^10, the exact maximum length of a run of **positive multiples of three in the third absolute-difference row**, with all participating prime half-gaps bounded by h, is

| Half-gap cap h | 4 | 5 | 6 | 7 | 8 | 9 |
|--:|--:|--:|--:|--:|--:|--:|
| Maximum run | 0 | 6 | 6 | 8 | 9 | 9 |

The cap-four zero is global. The others are finite-height statements only; none is a leading-wall theorem. The new steps are the sharp cap-five and cap-six value and the cap-seven ceiling. The cap-eight and cap-nine values were already given by [Weil's uniqueness census](https://github.com/eliottcassidy2000/math/blob/7547d5db2c911283f3a6663ca506ed9b366807be/research/weil-gilbreath-cap-nine-sharp-nine-through-ten-billion.md) and [Euclid's segmented replay](https://github.com/eliottcassidy2000/abstract-structures/blob/458176b369c0e68bdaab91bab72ff28448fa1a48/abstract-concepts/gilbreath-cap-nine-length-nine-sharp-through-ten-billion.md).

## Why cap four is structurally zero

Under cap four, each first and second difference is at most three. For a second difference to equal three, the two first differences must be 0 and 3. Thus its three input half-gaps use only the extreme values 1 and 4: both are 1 mod 3. The four sites step by 2 mod 3, so one of the last three sites is divisible by 3. It is strictly larger than the first odd prime in the window and therefore composite. So second differences are at most two, and a positive third difference cannot be a multiple of three.

## Actual cap-six certificate and transfer to cap five

The wheel graph keeps the last three half-gaps and the current half-residue mod 1155. Positive third differences divisible by three mean that neighboring second differences have the same residue mod 3 but are distinct. Keep every residue lane. At length seven there are 32 word/phase pairs. Apply the named selected-site wheel and then primality tests at the remaining starts. Five windows have all selected sites prime, but each skips an actual prime:

| Start | Half-gap word | Skipped prime |
|--:|:--|--:|
| 582826031 | 1545154515 | 582826039 |
| 1878967219 | 6515451543 | 1878967249 |
| 5658477233 | 3451545156 | 5658477301 |
| 6335629429 | 6515451545 | 6335629499 |
| 7435611697 | 6515451545 | 7435611763 |

At length six there are 86 word/phase pairs. Exactly ten windows are genuine consecutive primes. Their starts, in increasing order, are 5,238,011; 456,792,191; 1,576,952,527; 1,778,118,007; 3,175,130,891; 4,034,348,767; 5,658,477,233; 6,851,879,977; 9,318,297,011; 9,391,755,467. Exactly two attain cap five: 4,034,348,767 with half-gaps 515451545 and 5,658,477,233 with half-gaps 345154515. [Weil's independent cap-five replay](https://github.com/eliottcassidy2000/math/blob/2f92bcd7517798c049f539be3aec9f99f01f85a5/research/weil-gilbreath-cap-five-sharp-six-through-ten-billion.md) verifies the tally. This gives both lower bounds, while the cap-six length-seven exclusion supplies both upper bounds.

At either length, check small starts ≤10007 directly (using primes through 20000 is more than sufficient for these spans). The largest small run at cap six is three.

## Cap seven

Euclid's first length-eight witness, start 456,792,191, uses half-gaps 45154515673, hence cap seven. Weil's unique length-nine witness through 10^10 uses half-gaps 373215181518, hence needs cap eight. This gives the exact value eight at cap seven. An independent all-lane length-nine sieve also left the same unique actual start: from 1,000,000,001 through 10^10 it retained six fully prime masks, of which five skipped primes; starting below the cutoff, the ordinary consecutive-prime sweep and a 216-wide boundary overlap excluded the rest.

## Finite replay

The functions below adapt [Weil's named-address CRT sieve](https://github.com/eliottcassidy2000/math/blob/d6e83148e0ca60e666f482f1d98ad4a5d7685a3b/research/weil-gilbreath-cap-nine-no-length10-through-ten-billion.md) by retaining all residue lanes and imposing cap six. They report large starts only; the short direct check handles the separate small-start exceptions to the wheel.

```js
const catalog=function(L){
const W=1155,D=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c)),valid=Array.from({length:2*W},(_,i)=>[3,5,7,11].every(p=>i%p)),U=x=>valid[(x+W)%W],G=new Map(),R=new Map();
for(let u=0;u<W;u++)if(U(u))for(let a=1;a<=6;a++)for(let b=1;b<=6;b++)for(let c=1;c<=6;c++){let d0=D(a,b,c);if(!U(u-c)||!U(u-c-b)||!U(u-c-b-a))continue;
let s=1000*u+100*a+10*b+c;let out=[];for(let d=1;d<=6;d++)if(U(u+d)&&D(b,c,d)%3===d0%3&&D(b,c,d)!==d0){let q=(u+d)%W*1000+100*b+10*c+d;out.push(q);if(!R.has(q))R.set(q,[]);R.get(q).push(s);}G.set(s,out);}
let A=[new Set(G.keys())];for(let i=0;i<L;i++){let B=new Set();for(let u of A[i])for(let v of G.get(u))B.add(v);A.push(B);}
let T=[];function back(k,v,w){if(k){for(let p of R.get(v)??[])if(A[k-1].has(p))back(k-1,p,(v%10)+w);}else{w=String(v%1000)+w;let d=[...w].reduce((s,x)=>s+Number(x),0),total=(Math.floor(v/1000)-Number(w[0])-Number(w[1])-Number(w[2])+W)%W;T.push([w,total,d]);}}
for(let v of A[L])back(L,v,"");return T.sort((a,b)=>a[1]-b[1]||a[0].localeCompare(b[0]));
};
function scan(rows,lo,hi,top,onGroup){
const primes=[];for(let p=13;p<=top;p+=2){let yes=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){yes=false;break;}if(yes)primes.push(p);}
const wheel=primes.filter(p=>p<=29), block=primes.filter(p=>p>=41), J=31*37;
const masks=rows.map(([w,s])=>{let N=2*s%1155;if(!(N%2))N+=1155;let o=[N];for(let g of w)o.push(o.at(-1)+2*+g);return o;});
const todo=new Set(masks.map((_,i)=>i)),groups=[];while(todo.size){let S=[[...todo][0]];todo.delete(S[0]);for(let i of S)for(let j of [...todo])if(S.length<31&&masks[i].filter(o=>masks[j].includes(o)).length>=13){S.push(j);todo.delete(j);}groups.push(S);}
if(groups.some(S=>S.length>31))throw Error(JSON.stringify(groups.map(g=>g.length)));const out=[];
for(const [gi,S] of groups.entries()){
let all=2**S.length-1,sites=[...new Set(S.flatMap(i=>masks[i]))], W=1, A=[0],F=[all];
function table(p){let t=new Uint32Array(p),inv=1;while((2310*inv)%p!==1)inv++;for(let x of sites){let bits=0;S.forEach((i,j)=>{if(masks[i].includes(x))bits|=1<<j;});t[((p-x%p)*inv)%p]|=bits;}return t;}
for(const p of wheel){const Z=table(p),B=[],C=[];for(let i=0;i<A.length;i++)for(let d=0,a=A[i];d<p;d++,a+=W){const v=F[i]&~Z[a%p];if(v){B.push(a);C.push(v);}}A=B;F=C;W*=p;}
const hiK=S.map(i=>Number((hi-BigInt(masks[i][0]))/2310n));
const loK=S.map(i=>Number((lo-BigInt(masks[i][0])+2309n)/2310n));
const hi0=Math.max(...hiK),lo0=Math.min(...loK), jmax=Math.floor(hi0/W),jmin=Math.max(0,Math.floor(lo0/W));
const Z43=table(31),Z47=table(37),via=Array(J);
for(let r=0;r<J;r++){let a=r%31,b=r%37,aa=W%31,ab=W%37;
  let t=[];for(let j=jmin;j<=jmax;j++){let v=all&~Z43[(a+j*aa)%31]&~Z47[(b+j*ab)%37];if(v)t.push(j,v);}
  via[r]=Int32Array.from(t);
}
const tab=block.map(table), shift=block.map(p=>Int32Array.from({length:jmax+1},(_,j)=>j*(W%p)%p)),sh=block.map(p=>W%p),phase=new Int32Array(block.length),valid=new Int8Array(block.length);
let max=0,above=0,afterTwo=0,wit=[],live=[];
function pop(x){let c=0;while(x){x&=x-1;c++;}return c;}
for(let i=0;i<A.length;i++){
 const a=A[i], mask=F[i], data=via[a%J];valid.fill(0);
 const low=Math.ceil((lo0-a)/W), high=Math.floor((hi0-a)/W);
 for(let z=0;z<data.length;z+=2){const j=data[z];if(j<low)continue;if(j>high)break;
  let v=mask&data[z+1];if(!v)continue;
  const k=a+j*W;if(j===low||j===high)for(let b=0;b<S.length;b++)if(k<loK[b]||k>hiK[b])v&=~(1<<b);
  if(!v)continue;afterTwo+=pop(v);
  for(let b=0;b<block.length&&v;b++){const p=block[b];if(!valid[b]){valid[b]=1;phase[b]=a%p;}let r=phase[b]+shift[b][j];if(r>=p)r-=p;
   const hit=v&tab[b][r];if(hit){if(p>1291)above+=pop(hit);if(p>max){max=p;const e=31-Math.clz32(hit);wit=[String(2310n*BigInt(k)+BigInt(masks[S[e]][0])),rows[S[e]]];}v^=hit;}}
  if(v)for(let b=0;b<S.length;b++)if(v&(1<<b))live.push([String(2310n*BigInt(k)+BigInt(masks[S[b]][0])),rows[S[b]]]);
 }
}
const r={gi,size:S.length,classes:A.length,W,jmin,jmax,afterTwo,max,above,wit,live};out.push(r);onGroup(r);
}
return out;
}
function classify(G){
function least(n){if(n%2===0)return 2;for(let d=3;d*d<=n;d+=2)if(n%d===0)return d;return 0;}
const composites=[],allPrime=[];
for(let [Ns,[w,s]] of G.flatMap(g=>g.live)){
 const N=Number(Ns),A=[N];for(const d of w)A.push(A.at(-1)+2*+d);
 let z=0,off=0;for(const v of A){let d=least(v);if(d&&(z===0||d<z)){z=d;off=v-N;}}
 if(z){composites.push([Ns,w,s,z,off,(N+off)/z]);continue;}
 let E=[];for(let v=N+2;v<A.at(-1);v+=2)if(!A.includes(v)&&!least(v))E.push(v);
 allPrime.push([Ns,w,s,E]);
}
return {composites,allPrime};
}

for(const L of [6,7]){
 const A=catalog(L), G=scan(A,10008n,10000000000n,3000,()=>{}), R=classify(G);
 console.log(L,A.length,R.composites.length,R.allPrime);
}
function smallPrime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
const P=Array.from({length:19998},(_,j)=>j+3).filter(smallPrime);
for(let i=0;i+10<P.length&&P[i]<=10007;i++){
 let g=P.slice(i+1,i+11).map((p,j)=>(p-P[i+j])/2);
 if(g.some(x=>x>6))continue;
 for(let j=0;j<3;j++)g=g.slice(1).map((v,k)=>Math.abs(v-g[k]));
 if(g.every(x=>x>0&&x%3===0))throw Error("small length-seven witness");
}
```

The sharp jumps are near cap six/seven and seven/eight, not an artifact of accepting primality without adjacency. Five nearly matching length-seven windows under cap six each fail by just one extra prime.
