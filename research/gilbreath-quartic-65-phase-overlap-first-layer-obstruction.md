# The universal 65-cycle without overlap fails at the fifth layer with overlap

[Hadamard's corrected one-bit period](https://github.com/eliottcassidy2000/each-problem/blob/432e3ffc57d43b4f5a2c2e134155f889832bdc04/gilbreath/quartic-alias-physical-one-bit-period-65.md) is 65 without a handoff guard. With either contiguous two-checkpoint guard containing the first new phase, **intercept zero excludes every schedule whose period has gcd 65 with 15015**. It is not a failure specific to one chosen start or to a one-lap diagonal: every allowed phase-1 state dies before it can enter phase 5.

```
guard                  phase 1   2   3   4   5
current and next           27  24  20  16   0
previous and current       27  18  12  16   0
previous/current/next      27  18  10   8   0
```

The two short-guard rows have sharp failure layer from this entry. They exclude *all* longer periods seeing only 65 checkpoint classes, since any such periodic sequence has to cross phases 1–5 at least once. For comparison, the previous/current guard at the same intercept also gives finite obstructions at mod 105 (empty phase 10), mod 195 (all states from phase 1 die at phase 8) and mod 325 (die at phase 5); these do not enumerate all remaining possible universal periods.

Let A_p be the states safe on phase p, and G_p the intersection of A over the guard window at an incoming phase p. If S was reachable on the previous phase, then the new reachable set is the union
```
(S ∩ A_p) ∪ (one-bit-neighborhood(S ∩ G_p) ∩ G_p).
```
The first term carries holds without testing an unnecessary overlap. Including loops in the neighborhood in the second term is harmless since those loops already occur in the first. CRT produces A by projecting every actual stop in a full 15015-lap to the gcd modulus. The replay uses bitsets for the same recurrence and reports the first empty frontier rather than a single rejected endpoint.

```js
const certificate=()=>{
function build(){
 const W=15015, P=[3,5,7,11,13], D=[0,2,6,8,30,32,36,38], N=D.map((d,i)=>d+(i<4?60:-60));
 const E=Array.from({length:81},(_,t)=>{let e=0;for(let i=0;i<4;i++){let u=t%3;t=(t-u)/3;if(u)e|=1<<(i+4*(u-1));}return e});
 const G=E.map((_,i)=>E.map((__,j)=>j).filter(j=>{let a=i,b=j,d=0;for(let k=0;k<4;k++,a=Math.floor(a/3),b=Math.floor(b/3))d+=Math.abs(a%3-b%3);return d===1}));
 const rows=[];
 for(let s=0;s<W;s++){if(!D.every(d=>P.some(p=>(s+d)%p===0)))continue;
  let A=0,B=0;for(let i=0;i<8;i++){if(P.slice(0,4).some(p=>(s+D[i])%p===0))A|=1<<i;if(P.some(p=>(s+N[i])%p===0))B|=1<<i;}
  rows.push([s,E.map((e,i)=>(A&(255^e))===(255^e)&&(B&e)===e?i:-1).filter(i=>i>=0)]);
 }
 if(rows.length!==224)throw Error("row count");
 return {E,G,rows};
}
const data=build();
const result=(()=>{
const {rows,E}=data,W=15015,M=(1n<<81n)-1n;
const X=rows.map(r=>M^r[1].reduce((m,i)=>m|1n<<BigInt(i),0n));
const hot=Array.from({length:W},()=>[]);for(let j=0;j<W;j++){let v=((j*j%W)**2+3*j)%W;for(let z=0;z<rows.length;z++)hot[(rows[z][0]-v+W)%W].push(j*256+z);}
const move=E.map(e=>E.reduce((m,f,i)=>{let d=e^f;return !d||!(d&(d-1))?m|1n<<BigInt(i):m},0n));
const t=Array.from({length:11},(_,i)=>Array.from({length:256},(_,b)=>{let m=0n;for(let j=0;j<8&&i*8+j<81;j++)if(b>>j&1)m|=move[i*8+j];return m;}));
const spread=q=>{let m=0n;for(let i=0;q;i++,q>>=8n)m|=t[i][Number(q&255n)];return m;};

const res=[];
for(const spec of [[65,0,2],[65,1,1],[65,1,2],[105,1,1],[195,1,1],[325,1,1]]){
const [g,h,k]=spec;let bad=null;
for(let b=0;b<W;b++){
 const A=Array(g).fill(M);for(const x of hot[b])A[(x>>8)%g]&=X[x&255];
 const guard=A.map((_,p)=>{let v=M;for(let j=-h;j<k;j++)v&=A[(p+j+g)%g];return v;});
 const adv=(q,p)=>(q&A[p])|(spread(q&guard[p])&guard[p]);
 const i=A.findIndex((_,p)=>adv(A[(p+g-1)%g],p)===0n);
 if(i>=0){bad=[b,i,A[(i+g-1)%g].toString(16),A[i].toString(16),guard[i].toString(16)];break;}
 let i0=0;for(let i=1;i<g;i++)if(A[i].toString(2).replace(/0/g,"").length<A[i0].toString(2).replace(/0/g,"").length)i0=i;
 let ok=false,R=[];
 for(let z=A[i0];z&&!ok;z&=z-1n){const k=z&-z;let x=k;for(let i=1;i<=g&&x;i++)x=adv(x,(i+i0)%g);ok=!!(x&k);R.push(x);}
 if(!ok){let z=A[i0],tt=[z.toString(2).replace(/0/g,"").length];for(let j=1;j<=g&&z;j++){z=adv(z,(i0+j)%g);tt.push(z.toString(2).replace(/0/g,"").length);}bad=[b,i0,tt];break;}
}
res.push([spec,bad]);}return res;})();
return result;
};
if(JSON.stringify(certificate())!=="[[[65,0,2],[0,1,[27,24,20,16,0]]],[[65,1,1],[0,1,[27,18,12,16,0]]],[[65,1,2],[0,1,[27,18,10,8,0]]],[[105,1,1],[0,10,\"1ffffffffffffffffffff\",\"0\",\"0\"]],[[195,1,1],[0,1,[27,27,54,81,27,27,54,0]]],[[325,1,1],[0,1,[27,27,18,27,0]]]]")throw Error("guarded first frontier");
```
