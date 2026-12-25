import ctypes as c, pathlib as p,sys
lib=c.CDLL('libarchive.so.13')
def bind(name,args,ret):
 f=getattr(lib,name);f.argtypes=args;f.restype=ret;return f
ptr=c.c_void_p; string=c.c_char_p; integer=c.c_int; size=c.c_size_t
a=bind('archive_read_new',[],ptr)()
for n in ['archive_read_support_filter_all','archive_read_support_format_all']:bind(n,[ptr],integer)(a)
openfile=bind('archive_read_open_filename',[ptr,string,size],integer)
head=bind('archive_read_next_header',[ptr,c.POINTER(ptr)],integer)
path=bind('archive_entry_pathname',[ptr],string)
length=bind('archive_entry_size',[ptr],c.c_int64)
typ=bind('archive_entry_filetype',[ptr],integer)
error=bind('archive_error_string',[ptr],string)
read=bind('archive_read_data',[ptr,ptr,size],c.c_ssize_t)
skip=bind('archive_read_data_skip',[ptr],integer)
assert openfile(a,sys.argv[1].encode(),65536)==0,error(a)
out=p.Path(sys.argv[2]) if len(sys.argv)>2 else None
e=ptr();buf=c.create_string_buffer(1048576)
while True:
 r=head(a,c.byref(e))
 if r==1:break
 if r<0:raise RuntimeError(error(a))
 s=path(e).decode();L=length(e);print(s,L,flush=True)
 dest=p.PurePosixPath(s);assert not dest.is_absolute() and '..' not in dest.parts
 if out and typ(e)==0o100000:
  f=out/dest;f.parent.mkdir(parents=True,exist_ok=True)
  with f.open('wb') as fd:
   while True:
    n=read(a,buf,len(buf))
    if n<0:raise RuntimeError(error(a))
    if n==0:break
    fd.write(buf.raw[:n])
  assert f.stat().st_size==L
 else:skip(a)

