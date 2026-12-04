from pathlib import Path
from contextlib import contextmanager
import sqlite3
import hashlib
import json
import uuid
from datetime import datetime, timezone
from .model import Invalid

def now():
    return datetime.now(timezone.utc).isoformat()

def digest(data):
    return hashlib.sha256(data).hexdigest()

class Library:
    def __init__(self, root):
        self.root=Path(root)
        self.root.mkdir(parents=True, exist_ok=True)
        (self.root/'blobs').mkdir(exist_ok=True)
        with self.db() as db:
            db.executescript('''
            CREATE TABLE IF NOT EXISTS sources(id TEXT PRIMARY KEY, name TEXT NOT NULL, role TEXT NOT NULL,
              sha TEXT NOT NULL, created TEXT NOT NULL, width INTEGER NOT NULL, height INTEGER NOT NULL,
              pitch REAL NOT NULL, origin TEXT NOT NULL);
            CREATE TABLE IF NOT EXISTS findings(id TEXT PRIMARY KEY, title TEXT NOT NULL,
              created TEXT NOT NULL, document TEXT NOT NULL);
            ''')
    @contextmanager
    def db(self):
        db=sqlite3.connect(self.root/'library.sqlite',timeout=10)
        db.row_factory=sqlite3.Row
        try:
            yield db
            db.commit()
        finally:
            db.close()
    def blob(self,raw):
        sha=digest(raw)
        path=self.root/'blobs'/sha
        if not path.exists():
            temp=path.with_suffix('.'+uuid.uuid4().hex)
            temp.write_bytes(raw)
            temp.replace(path)
        return sha
    def add(self,name,role,raw,shape,pitch,origin):
        if role not in ('mask','target','micrograph','psf'):
            raise Invalid('Unknown source role')
        sid=uuid.uuid4().hex
        sha=self.blob(raw)
        with self.db() as db:
            db.execute('INSERT INTO sources VALUES(?,?,?,?,?,?,?,?,?)',
                (sid,str(name)[:100],role,sha,now(),shape[1],shape[0],pitch,str(origin)[:600]))
        return self.source(sid)
    def sources(self):
        with self.db() as db:
            return [dict(row) for row in db.execute('SELECT * FROM sources ORDER BY created DESC')]
    def source(self,sid):
        with self.db() as db:
            row=db.execute('SELECT * FROM sources WHERE id=?',(sid,)).fetchone()
        if not row:
            raise Invalid('Source was not found')
        return dict(row)
    def bytes(self,sid):
        source=self.source(sid)
        raw=(self.root/'blobs'/source['sha']).read_bytes()
        if digest(raw)!=source['sha']:
            raise Invalid('Original digest mismatch')
        return raw
    def save(self,title,document):
        fid=uuid.uuid4().hex
        title=str(title).strip()[:140]
        if not title:
            raise Invalid('Name the saved finding')
        document=json.loads(json.dumps(document,allow_nan=False))
        source_ids=[document['source_id']]
        if document.get('comparison_id'):
            source_ids.append(document['comparison_id'])
        document['originals']={sid:self.source(sid)['sha'] for sid in source_ids}
        with self.db() as db:
            db.execute('INSERT INTO findings VALUES(?,?,?,?)',(fid,title,now(),json.dumps(document,allow_nan=False)))
        return self.finding(fid)
    def finding(self,fid):
        with self.db() as db:
            row=db.execute('SELECT * FROM findings WHERE id=?',(fid,)).fetchone()
        if not row:
            raise Invalid('Finding was not found')
        result=dict(row)
        result['document']=json.loads(result['document'])
        return result
    def findings(self):
        with self.db() as db:
            return [dict(row) for row in db.execute('SELECT id,title,created FROM findings ORDER BY created DESC')]
