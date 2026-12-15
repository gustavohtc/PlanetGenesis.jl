const fs=require('fs'),vm=require('vm'),path=require('path')
for(const file of process.argv.slice(2)){
 const html=fs.readFileSync(file,'utf8')
 for(const m of html.matchAll(/href="([^"]+)"/g)){
    if(!fs.existsSync(path.join(path.dirname(file),m[1])))throw Error(m[1])
 }
 let counter=0
 const canvas=()=>({parentElement:{querySelector:()=>({})},getContext:()=>({createImageData:(w,h)=>({data:new Uint8ClampedArray(w*h*4)}),putImageData(im){if(!im.data.some(v=>v>0))throw Error("blank");counter++}})})
 const groups=Array.from(html.matchAll(/<canvas/g),canvas)
 const dom={input:{value:12},select:{selectedIndex:0},output:{},button:{},span:{}}
 const sandbox={atob,document:{querySelector:k=>dom[k],querySelectorAll:k=>groups}}
 vm.runInNewContext(html.split('<script>')[1].split('</script>')[0]+
 ';for(let field=0;field<3;field++){f.selectedIndex=field;for(let k=0;k<=t.max;k++){t.value=k;draw()}}',sandbox)
 console.log(file,counter)
}
