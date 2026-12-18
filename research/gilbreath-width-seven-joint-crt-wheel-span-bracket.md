# The joint CRT histogram forces a longer strict width-seven window

The [sharp admissible minimum 150](https://github.com/eliottcassidy2000/math/blob/7a7882e7581d93cd3d2346a8269cd3af95e70183/research/gilbreath-width-seven-sharp-wheel-admissible-span-150.md) has the full histograms separately at 3,5,7. Requiring that the histograms match **jointly at 3 and 5**, while retaining the separate 7-histogram, genuinely raises the threshold:

| Required matching in addition to admissibility | Width-seven strict half-span bracket |
|---|---:|
| 3, 5, 7 separately | 150 (independently reproduced) |
| 15 and 7 separately | 281–450 |
| 105 | 341–2250 (lower endpoint from Hadamard's stronger search below) |

The other comparison data remain unchanged: the endpoint gaps and span, exact first three moments, and all 21 signs. The distinguishing read is the integer apex. These are necessary-condition templates for odd primes, not claims about consecutive-prime realization. The lower cuts in the table are finite; neither new minimum is claimed exact. For 105, the direct replay here goes through 280, and [Hadamard's independent reduced search](https://github.com/eliottcassidy2000/math/blob/3105d4772e55361793be0843f258bbcaded62441/research/gilbreath-width-seven-merged105-exclude340.md) supersedes it through 340.

## Upper endpoints and the joint wheel

Use the normalized half-offset tapes
```
A: (0,1,25,36,124,142,145,150)
B: (0,1,22,40,121,144,145,150).
```
The apices are 3 and 1. The union occupies respectively 2,4,6,6 residues at 3,5,7,11. There are at most 12 distinct positions in the union, so larger odd primes cannot kill it. In the doubled offset coordinates the union also misses an even residue class modulo 2. Dilation keeps admissibility (a unit permutes residues, and a nonunit sends all positions to one residue), all 21 strict signs, and the three equal moments. It scales the two apices. Scale by 3 to turn the mod-15 requirement into the original mod-5 requirement and keep the mod-7 agreement. Scale by 15 to turn mod 105 into mod 7.

The need for a common matching at the product modulus here parallels the [split-frontier matching calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/3926be886a30ae1792bfda1a23f3bc727d70c895/abstract-concepts/gilbreath-ideal-moment-split-frontier-matching-loss.md). The former asks for a minimum span after requiring joint residue equality; the latter prices disagreement for a given pair. As an unrelated occurrence of 150, the [full-star Moore-57 bound](https://github.com/eliottcassidy2000/math/blob/1c57c70210b839d62119fe159971ed117902d7a7/research/moore57-double-gewirtz-real-reshuffle-rank-at-least-150.md) is a rational rank floor conditional on two marked ends, not a prime-window length.

## Replay

Inherit the complete [tetrahedral parametrization](https://github.com/eliottcassidy2000/math/blob/c7118e8c263bdbc4f2529b433fe2e1cd8f7d6767/research/gilbreath-width-seven-strict-span-113.md). Group by the two centered moments, integrality class, and the internal sign tape. Histograms of free quartets can be compared before choosing their common translation: the common pins cancel, and translation just permutes residue classes. Discard a free quartet already covering any wheel prime 3,5,7; filling it with pins cannot repair it. At H=280 with histograms mod 15 and 7 matched, the arithmetic and wheel filters send 12,207,334 pin fillings to the full sign/apex test and none survives. Mod 105 fails before choosing pins. The joint-admissibility mode below tests the possible obstructions at 3,5,7 only; to prove the first row for the full wheel, check the two extremal pairs at 11 as well, since the union of two tapes has at most 12 distinct offsets.

~~~js
function census(H,mode=0,match=[]){
const fibers=new Map(), W=[3,5,7], full=[7,31,127], A=new Int32Array(8),B=new Int32Array(8),g=new Int32Array(7);
let lo=H+1,result=[],pairs=0,tested=0;
function score(x){let sig=0;for(let j=0;j<7;j++)g[j]=x[j+1]-x[j];for(let n=6;n>0;n--)for(let j=0;j<n;j++){const d=g[j+1]-g[j];if(!d)return -1;sig=sig*2+(d>0);g[j]=Math.abs(d);}return sig*(H+1)+g[0];}
function bit(x,p){return 1<<((x%p+p)%p);}
for(let a=2;a<2*H;a++)for(let b=2-a%2;b<a&&a+b<=2*(H-4);b+=2)for(let c=2-b;c<b;c+=2){
 if(!c)continue;
 const u=[-a-b-c,-a+b+c,a-b+c,a+b-c];
 let h0=u[1]-u[0],h1=u[2]-u[1],h2=u[3]-u[2],d1=h1-h0,d2=h2-h1,d3=Math.abs(d2)-Math.abs(d1);if(!d1||!d2||!d3)continue;
 const q=8*((a*a+b*b+c*c)*4+((u[0]%4+4)%4))+(d1>0)*4+(d2>0)*2+(d3>0);
 const key=(a*b*c)*((48*H*H+2)*32)+q;
 let V=fibers.get(key);if(!V){fibers.set(key,[u]);continue;}
 for(const v of V){
   pairs++;
   const L=Math.min(u[0],v[0]), R=Math.max(u[3],v[3]),D=(R-L)/4;
   const U=u.map(z=>(z-L)/4),V=v.map(z=>(z-L)/4);
   let M=[],N=[];
   for(let j=0;j<3;j++){const p=W[j];M.push(U.reduce((m,x)=>m|bit(x,p),0));N.push(V.reduce((m,x)=>m|bit(x,p),0));}
   if(M.some((m,j)=>m===full[j]||N[j]===full[j]||(mode===1&&(m|N[j])===full[j])))continue;
   if(mode>=2&&[...W,...match].some(p=>{const Y=U.map(x=>x%p).sort().join(),Z=V.map(x=>x%p).sort().join();return Y!==Z;}))continue;
   for(let j=2;j+D+2<=Math.min(lo,H);j++){
     for(let k=0;k<4;k++){A[k+2]=j+U[k];B[k+2]=j+V[k];}
     for(let x=1;x<j;x++){A[1]=B[1]=x;
       let m=[],n=[];for(let i=0;i<3;i++){const p=W[i],k=j%p,f=full[i],rot=z=>((z<<k)|(z>>(p-k)))&f;const b=1|bit(x,p);m.push(rot(M[i])|b);n.push(rot(N[i])|b);}
       if(m.some((z,i)=>z===full[i]||n[i]===full[i]||(mode===1&&(z|n[i])===full[i])))continue;
       for(let y=j+D+1;y<Math.min(lo,H);y++){A[6]=B[6]=y;
         const f=m.map((z,i)=>z|bit(y,W[i])),g=n.map((z,i)=>z|bit(y,W[i]));
         if(f.some((z,i)=>z===full[i]||g[i]===full[i]||(mode===1&&(z|g[i])===full[i])))continue;
         for(let S=y+1;S<=Math.min(lo,H);S++){
           if(f.some((z,i)=>{let b=bit(S,W[i]);return (z|b)===full[i]||(g[i]|b)===full[i]||(mode===1&&(z|g[i]|b)===full[i]);}))continue;
           A[7]=B[7]=S;tested++;
           const a=score(A);if(a<0)continue;const b=score(B);
           if(b<0||a===b||Math.floor(a/(H+1))!==Math.floor(b/(H+1)))continue;
           if(S<lo){lo=S;result=[];}result.push([Array.from(A),Array.from(B),a%(H+1),b%(H+1)]);
         }
       }
     }
   }
 }
 V.push(u);
}
return {lo,result,pairs,tested};
}
function run(H,mode,match,lo,n,tested) {
 const z=census(H,mode,match);
 if(z.lo!==lo||z.result.length!==n||z.tested!==tested)throw Error(JSON.stringify(z));
 console.log(H,mode,match,z);
}
run(175,0,[],150,2,2284342);
run(175,1,[],150,2,2237706);
run(175,2,[],150,2,2049472);
run(280,2,[15],281,0,12207334);
run(280,2,[105],281,0,0);
~~~
