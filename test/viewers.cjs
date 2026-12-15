const fs=require('fs'),vm=require('vm')
for(const file of process.argv.slice(2)){
let html=fs.readFileSync(file,'utf8')
let counter=0
const cvs=()=>({width:140,getContext:()=>({createImageData:()=>({data:new Uint8ClampedArray(140*140*4)}),putImageData(im){if(!im.data.some(v=>v>0))throw Error('blank');counter++}})})
const dom={canvas:[cvs(),cvs()],input:[{},{}],output:[{},{}],select:{selectedIndex:0},span:{},i:{style:{}},button:{}}
let sandbox={atob,document:{getElementById:()=>({}),querySelector:k=>dom[k],querySelectorAll:k=>dom[k]}}
vm.runInNewContext(html.split('<script>')[1].split('</script>')[0]+
';for(let f=0;f<3;f++){sel.selectedIndex=f;for(let k=0;k<=t.max;k++){t.value=k;paint()}}',sandbox)
console.log(file,counter)
}
