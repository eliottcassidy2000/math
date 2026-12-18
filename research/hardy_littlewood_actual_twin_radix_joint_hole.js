const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const N=u=>32768*u+23217, a=N(25), b=N(13);
if(a!==842417||b!==449201||![a,a+2,b,b+2].every(prime))throw Error("prime witness");
if((a+1)%9||(a+1)%27===0||(b+3)%7||(b+3)%49===0)throw Error("valuation");
const w=u=>u.toString(2).replaceAll("0","").length;
if(w(13)!==3||w(25)!==3||w(34)!==2||23219>=32768)throw Error("histogram or suffix");
for(let u=0;u<64;u++)if(((N(u)+1)%9===0&&(N(u)+3)%7===0)!==(u===34))throw Error("CRT");
console.log("Passed: two actual twin pairs, exact distinct valuations, and no joint histogram report.");
