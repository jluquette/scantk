//! Just enough JSON for our own manifests and block headers: a value type, a parser and a writer.

use std::collections::BTreeMap;
use std::fmt::Write;

#[derive(Debug, Clone, PartialEq)]
pub enum J { Null, Bool(bool), Num(f64), Str(String), Arr(Vec<J>), Obj(Vec<(String, J)>) }

impl J {
    pub fn get(&self, key: &str) -> Option<&J> {
        if let J::Obj(v) = self { v.iter().find(|(k, _)| k == key).map(|(_, x)| x) } else { None }
    }
    pub fn str(&self) -> Option<&str> { if let J::Str(s) = self { Some(s) } else { None } }
    pub fn u64(&self) -> Option<u64> {
        if let J::Num(x) = self { if *x >= 0.0 && x.fract() == 0.0 { return Some(*x as u64); } }
        None
    }
    pub fn arr(&self) -> Option<&[J]> { if let J::Arr(v) = self { Some(v) } else { None } }
    pub fn s(x: &str) -> J { J::Str(x.into()) }
    pub fn n(x: u64) -> J { J::Num(x as f64) }
    pub fn obj(v: Vec<(&str, J)>) -> J { J::Obj(v.into_iter().map(|(k, x)| (k.to_string(), x)).collect()) }

    /// Pretty-printed with two-space indents.
    pub fn write(&self) -> String { let mut s = String::new(); self.w(&mut s, 0); s.push('\n'); s }

    fn w(&self, s: &mut String, ind: usize) {
        match self {
            J::Null => s.push_str("null"),
            J::Bool(b) => s.push_str(if *b { "true" } else { "false" }),
            J::Num(x) => { if x.fract() == 0.0 && x.abs() < 9e15 { let _ = write!(s, "{}", *x as i64); } else { let _ = write!(s, "{}", x); } }
            J::Str(t) => esc(s, t),
            J::Arr(v) => {
                if v.iter().all(|x| !matches!(x, J::Arr(_) | J::Obj(_))) {
                    s.push('[');
                    for (i, x) in v.iter().enumerate() { if i > 0 { s.push_str(", "); } x.w(s, ind); }
                    s.push(']');
                } else {
                    s.push_str("[\n");
                    for (i, x) in v.iter().enumerate() {
                        pad(s, ind + 1); x.w(s, ind + 1);
                        if i + 1 < v.len() { s.push(','); }
                        s.push('\n');
                    }
                    pad(s, ind); s.push(']');
                }
            }
            J::Obj(v) => {
                if v.is_empty() { s.push_str("{}"); return; }
                s.push_str("{\n");
                for (i, (k, x)) in v.iter().enumerate() {
                    pad(s, ind + 1); esc(s, k); s.push_str(": "); x.w(s, ind + 1);
                    if i + 1 < v.len() { s.push(','); }
                    s.push('\n');
                }
                pad(s, ind); s.push('}');
            }
        }
    }
}

fn pad(s: &mut String, ind: usize) { for _ in 0..ind { s.push_str("  "); } }

fn esc(s: &mut String, t: &str) {
    s.push('"');
    for c in t.chars() {
        match c {
            '"' => s.push_str("\\\""), '\\' => s.push_str("\\\\"), '\n' => s.push_str("\\n"),
            '\t' => s.push_str("\\t"), '\r' => s.push_str("\\r"),
            c if (c as u32) < 0x20 => { let _ = write!(s, "\\u{:04x}", c as u32); }
            c => s.push(c),
        }
    }
    s.push('"');
}

pub fn parse(text: &str) -> Result<J, String> {
    let b = text.as_bytes();
    let mut i = 0;
    let v = val(b, &mut i)?;
    ws(b, &mut i);
    if i != b.len() { return Err(format!("JSON: trailing text at byte {}", i)); }
    Ok(v)
}

fn ws(b: &[u8], i: &mut usize) { while *i < b.len() && b[*i].is_ascii_whitespace() { *i += 1; } }

fn val(b: &[u8], i: &mut usize) -> Result<J, String> {
    ws(b, i);
    let err = |i: usize| format!("JSON: unexpected text at byte {}", i);
    match b.get(*i) {
        Some(b'{') => {
            *i += 1;
            let mut v = Vec::new();
            ws(b, i);
            if b.get(*i) == Some(&b'}') { *i += 1; return Ok(J::Obj(v)); }
            loop {
                ws(b, i);
                let k = match val(b, i)? { J::Str(k) => k, _ => return Err(err(*i)) };
                ws(b, i);
                if b.get(*i) != Some(&b':') { return Err(err(*i)); }
                *i += 1;
                let x = val(b, i)?;
                v.push((k, x));
                ws(b, i);
                match b.get(*i) { Some(b',') => *i += 1, Some(b'}') => { *i += 1; return Ok(J::Obj(v)); } _ => return Err(err(*i)) }
            }
        }
        Some(b'[') => {
            *i += 1;
            let mut v = Vec::new();
            ws(b, i);
            if b.get(*i) == Some(&b']') { *i += 1; return Ok(J::Arr(v)); }
            loop {
                v.push(val(b, i)?);
                ws(b, i);
                match b.get(*i) { Some(b',') => *i += 1, Some(b']') => { *i += 1; return Ok(J::Arr(v)); } _ => return Err(err(*i)) }
            }
        }
        Some(b'"') => {
            *i += 1;
            let mut s = Vec::new();
            loop {
                match b.get(*i) {
                    None => return Err("JSON: unterminated string".into()),
                    Some(b'"') => { *i += 1; break; }
                    Some(b'\\') => {
                        let c = *b.get(*i + 1).ok_or("JSON: bad escape")?;
                        *i += 2;
                        match c {
                            b'n' => s.push(b'\n'), b't' => s.push(b'\t'), b'r' => s.push(b'\r'),
                            b'b' => s.push(8), b'f' => s.push(12),
                            b'u' => {
                                let h = std::str::from_utf8(b.get(*i..*i + 4).ok_or("JSON: bad escape")?).map_err(|_| "JSON: bad escape")?;
                                let cp = u32::from_str_radix(h, 16).map_err(|_| "JSON: bad escape")?;
                                *i += 4;
                                let ch = char::from_u32(cp).unwrap_or('\u{fffd}');
                                let mut buf = [0u8; 4];
                                s.extend_from_slice(ch.encode_utf8(&mut buf).as_bytes());
                            }
                            c => s.push(c),
                        }
                    }
                    Some(&c) => { s.push(c); *i += 1; }
                }
            }
            String::from_utf8(s).map(J::Str).map_err(|_| "JSON: bad UTF-8".into())
        }
        Some(b't') if b[*i..].starts_with(b"true") => { *i += 4; Ok(J::Bool(true)) }
        Some(b'f') if b[*i..].starts_with(b"false") => { *i += 5; Ok(J::Bool(false)) }
        Some(b'n') if b[*i..].starts_with(b"null") => { *i += 4; Ok(J::Null) }
        Some(c) if *c == b'-' || c.is_ascii_digit() => {
            let st = *i;
            while *i < b.len() && (b[*i].is_ascii_digit() || b"+-.eE".contains(&b[*i])) { *i += 1; }
            std::str::from_utf8(&b[st..*i]).unwrap().parse::<f64>().map(J::Num).map_err(|_| err(st))
        }
        _ => Err(err(*i)),
    }
}

/// For tests and the viewer: an object as a sorted map.
#[allow(dead_code)]
pub fn as_map(j: &J) -> BTreeMap<String, J> {
    if let J::Obj(v) = j { v.iter().cloned().collect() } else { BTreeMap::new() }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn round_trip() {
        let j = J::obj(vec![("a", J::n(3)), ("b", J::Arr(vec![J::s("x\"y"), J::Null])), ("c", J::obj(vec![("d", J::Bool(true))]))]);
        assert_eq!(parse(&j.write()).unwrap(), j);
        assert_eq!(parse(r#"{"k": [1, 2.5, "A"]}"#).unwrap().get("k").unwrap().arr().unwrap()[2], J::s("A"));
    }
}
