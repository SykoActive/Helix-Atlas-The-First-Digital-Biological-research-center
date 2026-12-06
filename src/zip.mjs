// Build a standards-compliant uncompressed ZIP of the small UTF-8 source files.
export function archiveSources(files){
  const utf8=new TextEncoder(),blocks=[],directory=[];
  function header(size){const bytes=new Uint8Array(size);return {bytes,v:new DataView(bytes.buffer)};}
  function checksum(bytes){let c=0xffffffff;for(const b of bytes){c^=b;for(let i=0;i<8;i++)c=(c>>>1)^((c&1)?0xedb88320:0);}return (c^0xffffffff)>>>0;}
  function join(parts){const result=new Uint8Array(parts.reduce((n,p)=>n+p.length,0));let offset=0;for(const p of parts){result.set(p,offset);offset+=p.length;}return result;}
  let position=0;
  for(const [name,text] of Object.entries(files)){
    const n=utf8.encode(name),data=utf8.encode(text),crc=checksum(data),h=header(30);
    h.v.setUint32(0,0x04034b50,true);h.v.setUint16(4,20,true);h.v.setUint16(6,0x800,true);h.v.setUint16(12,0x0021,true);h.v.setUint32(14,crc,true);h.v.setUint32(18,data.length,true);h.v.setUint32(22,data.length,true);h.v.setUint16(26,n.length,true);
    blocks.push(h.bytes,n,data);
    const c=header(46);c.v.setUint32(0,0x02014b50,true);c.v.setUint16(4,20,true);c.v.setUint16(6,20,true);c.v.setUint16(8,0x800,true);c.v.setUint16(14,0x0021,true);c.v.setUint32(16,crc,true);c.v.setUint32(20,data.length,true);c.v.setUint32(24,data.length,true);c.v.setUint16(28,n.length,true);c.v.setUint32(42,position,true);directory.push(c.bytes,n);position+=30+n.length+data.length;
  }
  const central=join(directory),end=header(22),count=Object.keys(files).length;
  end.v.setUint32(0,0x06054b50,true);end.v.setUint16(8,count,true);end.v.setUint16(10,count,true);end.v.setUint32(12,central.length,true);end.v.setUint32(16,position,true);return join([...blocks,central,end.bytes]);
}

