"""Launch an offline computation on macOS. No application roots beyond declared ones."""
from pathlib import Path
import datetime,subprocess,sys,os,json
box=Path(sys.argv[1]).resolve(strict=True); label=sys.argv[2]
i=sys.argv.index('--'); ro=[str(Path(x).resolve(strict=True)) for x in sys.argv[3:i]]
cmd=sys.argv[i+1:]; dest=box/'compute'; bind=box/'profiles'
tmp=dest/('tmp-'+label);tmp.mkdir(mode=0o700)
prefix=Path(sys.prefix).resolve()
system=['/System','/usr','/bin','/sbin','/dev','/private/etc','/Library/Apple','/Library/Developer','/Library/Frameworks','/opt/homebrew','/private/var/db/timezone',str(Path(sys.base_prefix).resolve()),str(prefix)]
def paths(items): return ' '.join('(subpath '+json.dumps(str(v))+')' for v in items)
policy='(version 1)\n(allow default)\n(deny network*)\n(deny file-read-data (subpath "/Users") (subpath "/Volumes") (subpath "/private/var/folders"))\n(deny file-write* (subpath "/Users") (subpath "/Volumes"))\n(allow file-read-data '+paths(system+[dest]+ro)+')\n(allow file-write* '+paths([dest,'/dev/null','/dev/tty'])+')\n'
profile=bind/(label+'.sb')
with profile.open('x') as f:f.write(policy)
env=dict(HOME=str(tmp),TMPDIR=str(tmp)+'/',PATH='/usr/bin:/bin:/usr/sbin:/sbin:/usr/local/bin:/opt/homebrew/bin',LC_ALL='C.UTF-8',HF_HUB_OFFLINE='1',TOKENIZERS_PARALLELISM='false',PYTHONNOUSERSITE='1',PYTHONDONTWRITEBYTECODE='1',R_LIBS_USER=str(dest/'libR'),CLANG_MODULE_CACHE_PATH=str(tmp/'clangcache'))
args=['/usr/bin/sandbox-exec','-f',str(profile)]+cmd
with (bind/(label+'.json')).open('x') as f:json.dump(dict(utc=datetime.datetime.now(datetime.UTC).isoformat(),cmd=args,cwd=str(dest),env=env),f,indent=2)
sys.exit(subprocess.run(args,cwd=dest,env=env).returncode)
