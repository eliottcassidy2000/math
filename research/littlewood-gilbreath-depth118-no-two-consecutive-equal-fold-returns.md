# The depth-118 six-fold tie cannot persist to the next right-edge driver

The [first equal-height six-fold pair](https://github.com/eliottcassidy2000/abstract-structures/blob/ab9095f95c8d2d88d895a03a0519a46079e70beb/abstract-concepts/gilbreath-depth118-first-parity-matched-six-fold-return.md) shows that the step-30 and step-210 rails can match the returned giant in row 6, after a reflection. **No admissible pair of starts at any height can match both rows 6 and 7.** Equality in both rows occurs on 13 positive integer pairs before the wheel, of which 12 fail mod 7 on the step-30 rail and the remaining one fails mod 23. Each also fails independently on the step-210 rail. Thus only two prime registers are needed for the exclusion. This strengthens a single-row open-ended comparison; it does not require a cutoff on allowed starts.

At the earlier first six-fold return, the row-7 drivers are already separated by 165,836. Their exact values are 33230699894622896822595176507108143 and 33230699894622896822595176506942307, respectively, for step 30 and step 210. The parity agrees there too. In fact throughout the rail, row 7 modulo two includes the first half-gap once (all binomial coefficients of row seven are odd), so any integer tie at row 7 would itself force matching first-gap parity.

## Two old gaps suffice for the full symbolic calculation

Use the [signed post-giant convention](./hardy-gilbreath-depth118-signed-transport-after-giant.md), with G the rightmost old gap and J the one immediately preceding G. For first half-gap f>0 and rail half-step a=15 or 105, the raw input for these two outputs is (J,G,f,a,a,a,a,a). Its last single cell is the row-7 driver; the rightmost entry of the preceding two-cell row is row 6. No other old columns are used.

Fold piecewise-affine functions on positive integer f using the exact inverse sign threshold for each affine difference. Merging identical adjacent pieces, row 6 gives 9 intervals and row 7 gives 32 on either rail. Their common refinement has 36 intervals on each, including the unbounded last interval. On a pair of intervals, equating the two marked outputs is a 2×2 linear system in the two first half-gaps. Of the 1,296 interval pairs, 1,160 have a nonzero determinant. All singular systems are inconsistent. The remaining systems produce just the 13 pairs within their prescribed integer intervals. The small missing-residue register from the first-return paper rejects the pairs as above; since a single veto suffices, no broader primality or consecutiveness inference is involved.

```js
const G=332306998946228968225951765070086145n,J=166153499473114484112975882535043073n;
const R=664613997892457936451903530140172290n;
const floor=(a,b)=>b<0n?floor(-a,-b):a/b-(a%b<0n?1n:0n),ceil=(a,b)=>-floor(-a,b),abs=a=>a<0n?-a:a,min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;
const mod=(a,b)=>(a%b+b)%b;
function intersect(a,b){let l=max(a[0],b[0]),u=a[1]===null?b[1]:b[1]===null?a[1]:min(a[1],b[1]);return u===null||u>=l?[l,u]:null;}
function append(z,row){let p=z.at(-1);if(p&&p[1]!==null&&p[1]+1n===row[0]&&p[2]===row[2]&&p[3]===row[3])p[1]=row[1];else z.push(row);}
function minus(P,Q){
 let Z=[];for(let x of P)for(let y of Q){const I=intersect(x,y);if(!I)continue;const [l,u]=I,m=x[2]-y[2],b=x[3]-y[3];if(!m){append(Z,[l,u,0n,abs(b)]);continue;}
 const cut=m>0n?ceil(-b,m):floor(-b,m)+1n;
 for(const [a,c,s] of [[1n,cut-1n,m>0n?-1n:1n],[max(1n,cut),null,m>0n?1n:-1n]]){
  const T=intersect(I,[a,c]);if(T)append(Z,[...T,s*m,s*b]);
 }
 }return Z;
}
function rows(d){
 const F=[[1n,null,1n,0n]],g=[[1n,null,0n,G]],j=[[1n,null,0n,J]],c=[[1n,null,0n,d]];
 let a=[j,g,F,c,c,c,c,c],B6;while(a.length>1){a=a.slice(1).map((x,i)=>minus(x,a[i]));if(a.length===2)B6=a[1];}const B7=a[0];
 return [B6,B7,B6.flatMap(x=>B7.flatMap(y=>{const I=intersect(x,y);return I?[[...I,x[2],x[3],y[2],y[3]]]:[]}))];
}
const bank=[[2,[1]],[3,[2]],[5,[3]],[7,[2]],[11,[4]],[13,[12]],[17,[4]],[19,[10]],[23,[10]],[29,[22]],[31,[22]],[37,[1,9]],[41,[5,6,38]],[43,[2,7,13,27,38]],[47,[14,30,40,41]]];
function veto(f,D){return bank.filter(([p,M])=>{const P=BigInt(p),v=Number(mod(R+2n*f,P));return M.every(m=>Array.from({length:6},(_,j)=>(v+j*D)%p).includes(m));}).map(([p])=>p);}
function test(){const [x0,x1,X]=rows(15n),[y0,y1,Y]=rows(105n);let dets=0,lin=[],sol=[],rat=0,within=0;
 for(const P of X)for(const Q of Y){const [fl,fu,a,b,c,d]=P,[gl,gu,e,f,g,h]=Q,K=f-b,J=h-d,det=c*e-a*g;
 if(!det){if(a*J===c*K&&e*J===g*K)lin.push([P,Q,K,J]);continue;}
 dets++;const p=e*J-g*K,q=a*J-c*K;
 if(!(p%det)&&!(q%det)){rat++;const u=p/det,v=q/det;if(u<fl||v<gl||(fu!==null&&u>fu)||(gu!==null&&v>gu))continue;within++;
 sol.push({u,v,parity:mod(u-v,2n)===0n,vetoA:veto(u,30),vetoB:veto(v,210),a,b,c,d,e,f,g,h});
 }
 }
 return {sizes:[x0.length,x1.length,X.length,y0.length,y1.length,Y.length],dets,lin,rat,within,sol};}
const z=test();
if(z.sizes.join()!=="9,32,36,9,32,36"||z.dets!==1160||z.lin.length||z.within!==13)throw Error("branches");
if(z.sol.some(x=>!x.parity||!x.vetoA.some(p=>p===7||p===23)||!x.vetoB.length))throw Error("wheel");
if(z.sol.filter(x=>x.vetoA.includes(7)).length!==12)throw Error("counts");
```

The exclusion uses the actual integer fold at both marked outputs, rather than another parity pattern or the earlier restriction to the subtraction chart. It is an exact comparison on this named synthetic tape, not a bound for actual prime gaps or a leading-wall argument.
