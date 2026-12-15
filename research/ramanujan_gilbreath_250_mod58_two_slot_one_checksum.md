# One checksum keeps 592 of the wider mod-58 lifts

Keep the two outer labels at offsets −14 and +240 of the [250-gap chart](https://github.com/eliottcassidy2000/math/commit/566e959c8e6ab2ced34fdf3f9017dd6b8077deab), the ordered residues mod 58, and the uniform exclusions at 3 and 5. The central gap need not be fixed. In the 1,120 increasing lifts let i,j be the shifts from the actual prime labels at raw offsets 0 and +125, in units of 58.

| (i,j) | Raw lifts | Lifts with an extra hot cell |
|---|---:|---:|
| (−4,−1) | 192 | 16 |
| (−4,0) | 192 | 16 |
| (−3,−1) | 224 | 0 |
| (−3,0) | 224 | 0 |
| (0,−1) | 144 | 1 |
| (0,0) | 144 | 0 |

Here “extra hot” means value >4 where the real row at depth ≥228 is ≤4, anywhere inside the contained cone. The full guard is inherited from the real chart if there are no extra hot cells. The [two named wheel checks](https://github.com/eliottcassidy2000/each-problem/commit/39b1698065c220ccdb68221bc8de439fedb160c6) at these positions still work on this wider strip (368 lifts). But a single weighted read
```
i+2j mod 5 lies in {0,2}
```
retains **592 lifts** and eliminates every bad lift. This is *the maximum any read of these two positions can retain*: every rejected pair contains a bad lift. It does not say 592 is optimal for unrestricted raw reads.

The modulus 5 is the least for a single linear residue read of these two positions retaining all 592. Moduli 2 and 4 alias (−4,0) with (0,0). Modulo 3, accepting (−3,−1) while rejecting (0,−1) is impossible because they are equal mod 3 before reading. Mod 3 does reproduce the smaller 368-lift divisibility certificate via i+j=0 mod 3. No one exact raw label can replace the checksum: one bad lift changes only +125 by −58, while another changes only 0,+146,+165 by −232,−58,−58. Their supports are disjoint. The first has an extra height 8 at (+228,230); the second has height 14 at (+228,228).

A raw sign, a local modulus check, and a linear checksum constrain different observations. In particular the [mod-46 first-sign counterexample](https://github.com/eliottcassidy2000/math/commit/b0a43a17bfc77d09785ba2a2ba9e2e6f0dcf0ab3) cannot be inferred from the success of this mod-58 test.

## Standalone replay
```js
const ok=(b,s)=>{if(!b)throw Error(s);};
const P=387096383,pr=[];
for(let x=P-4000;x<P+8000;x+=2){
 let yes=true;for(let d=3;d*d<=x;d+=2)if(x%d===0){yes=false;break;}if(yes)pr.push(x);
}
const h=pr.indexOf(P),A=pr.slice(h-14,h+241),n=A.length-1,r=[A[0]],M=58;
ok(n===254&&A[0]===387095867&&A[n]===387101107,"source");
for(let i=1;i<=n;i++)r.push(r[i-1]+1+(A[i]-A[i-1]-1)%M);
const K=(A[n]-r[n])/M,can=Array.from({length:n+1},()=>new Uint8Array(K+1));can[n][K]=1;
for(let i=n-1;i>=0;i--){let z=0;for(let k=K;k>=0;k--){z|=can[i+1][k];const x=r[i]+M*k;can[i][k]=z&&x%3!==0&&x%5!==0;}}
const step=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));
function fold(T,d){const x=Int32Array.from(T);for(let j=0;j<d;j++)for(let i=0;i<n-j;i++)x[i]=Math.abs(x[i+1]-x[i]);return x.slice(0,n+1-d);}
const ref=[fold(A,228)];while(ref.at(-1).length>1)ref.push(step(ref.at(-1)));
function first(T){
 let y=fold(T,228);
 for(let d=0;y.length;d++,y=step(y))for(let i=0;i<y.length;i++)
   if(y[i]>4&&ref[d][i]<=4)return [214+i+d,228+d,y[i]].join();
 return "";
}
const m=new Map(),S=[A[0]];let cnt=0,p3=0,p5=0;
function go(i,k){
 if(i>n){const a=(S[14]-A[14])/58,b=(S[139]-A[139])/58,bad=!!first(S),key=[a,b].join(),t=m.get(key)??[0,0];t[0]++;t[1]+=bad;m.set(key,t);
  cnt++;const z=((a+2*b)%5+5)%5;if(z===0||z===2){ok(!bad,"mod 5");p5++;}
  if((a+b)%3===0){ok(!bad,"mod 3");p3++;}
  return;
 }
 for(let j=k;j<=K;j++)if(can[i][j]){S[i]=r[i]+M*j;go(i+1,j);}
}
go(1,0);
ok(JSON.stringify(Object.fromEntries(m))==='{"-4,-1":[192,16],"-4,0":[192,16],"-3,-1":[224,0],"-3,0":[224,0],"0,-1":[144,1],"0,0":[144,0]}',"table");
ok(cnt===1120&&p3===368&&p5===592,"counts");
for(const [edits,cell] of [[[[125,-58]],"228,230,8"],[[[0,-232],[146,-58],[165,-58]],"228,228,14"]]){
 const T=A.slice();for(const [i,d] of edits)T[i+14]+=d;
 ok(T.every((x,i)=>x%3!==0&&x%5!==0&&(i===0||x>T[i-1])),"wheel");
 ok(first(T)===cell,"witness");
}
```
