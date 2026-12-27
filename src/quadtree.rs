use crate::body::Body;
#[cfg(not(target_arch = "x86_64"))]
use ultraviolet::f32x4;
use ultraviolet::Vec2;

#[derive(Clone, Copy)]
pub struct Quad {
    pub center: Vec2,
    pub size: f32,
}

impl Quad {
    pub fn new_containing(bodies: &[Body]) -> Self {
        let mut min_x = f32::MAX;
        let mut min_y = f32::MAX;
        let mut max_x = f32::MIN;
        let mut max_y = f32::MIN;

        for body in bodies {
            min_x = min_x.min(body.pos.x);
            min_y = min_y.min(body.pos.y);
            max_x = max_x.max(body.pos.x);
            max_y = max_y.max(body.pos.y);
        }

        let center = Vec2::new(min_x + max_x, min_y + max_y) * 0.5;
        let size = (max_x - min_x).max(max_y - min_y);

        Self { center, size }
    }

    #[inline]
    pub fn find_quadrant(&self, pos: Vec2) -> usize {
        ((pos.y > self.center.y) as usize) << 1 | (pos.x > self.center.x) as usize
    }

    #[allow(dead_code)]
    #[inline]
    pub fn into_quadrant(mut self, quadrant: usize) -> Self {
        self.size *= 0.5;
        self.center.x += ((quadrant & 1) as f32 - 0.5) * self.size;
        self.center.y += ((quadrant >> 1) as f32 - 0.5) * self.size;
        self
    }

    #[inline]
    pub fn subdivide(&self) -> [Quad; 4] {
        let half = self.size * 0.5;
        let quarter = self.size * 0.25;
        let x0 = self.center.x - quarter;
        let x1 = self.center.x + quarter;
        let y0 = self.center.y - quarter;
        let y1 = self.center.y + quarter;
        [
            Quad {
                center: Vec2::new(x0, y0),
                size: half,
            },
            Quad {
                center: Vec2::new(x1, y0),
                size: half,
            },
            Quad {
                center: Vec2::new(x0, y1),
                size: half,
            },
            Quad {
                center: Vec2::new(x1, y1),
                size: half,
            },
        ]
    }
}

#[derive(Clone)]
pub struct Node {
    pub children: usize,
    pub next: usize,
    pub pos: Vec2,
    pub mass: f32,
    pub quad: Quad,
}

impl Node {
    #[inline]
    pub fn new(next: usize, quad: Quad) -> Self {
        Self {
            children: 0,
            next,
            pos: Vec2::zero(),
            mass: 0.0,
            quad,
        }
    }

    #[inline]
    pub fn is_leaf(&self) -> bool {
        self.children == 0
    }

    #[inline]
    pub fn is_branch(&self) -> bool {
        self.children != 0
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.mass == 0.0
    }
}

#[repr(C, align(64))]
#[derive(Clone, Copy)]
struct GroupGeom {
    pos_x: [f32; 4],
    pos_y: [f32; 4],
    mass: [f32; 4],
    size_sq: [f32; 4],
}

pub struct Quadtree {
    pub t_sq: f32,
    pub e_sq: f32,
    pub nodes: Vec<Node>,
    pub parents: Vec<usize>,
    collapsed: Vec<u32>,
    group_geom: Vec<GroupGeom>,
    group_children: Vec<[u32; 4]>,
    build_stack: Vec<(usize, u32, u8)>,
    root_pos: Vec2,
    root_mass: f32,
    root_size_sq: f32,
    eval_ready: bool,
}

impl Quadtree {
    pub const ROOT: usize = 0;

    pub fn new(theta: f32, epsilon: f32) -> Self {
        Self {
            t_sq: theta * theta,
            e_sq: epsilon * epsilon,
            nodes: Vec::new(),
            parents: Vec::new(),
            collapsed: Vec::new(),
            group_geom: Vec::new(),
            group_children: Vec::new(),
            build_stack: Vec::new(),
            root_pos: Vec2::zero(),
            root_mass: 0.0,
            root_size_sq: -1.0,
            eval_ready: false,
        }
    }

    pub fn clear(&mut self, quad: Quad) {
        self.nodes.clear();
        self.parents.clear();
        self.nodes.push(Node::new(0, quad));
        self.eval_ready = false;
    }

    #[inline]
    fn subdivide(&mut self, node: usize) -> usize {
        self.parents.push(node);
        let children = self.nodes.len();
        self.nodes[node].children = children;

        let next = self.nodes[node].next;
        let quads = self.nodes[node].quad.subdivide();
        self.nodes.extend([
            Node::new(children + 1, quads[0]),
            Node::new(children + 2, quads[1]),
            Node::new(children + 3, quads[2]),
            Node::new(next, quads[3]),
        ]);

        children
    }

    pub fn insert(&mut self, pos: Vec2, mass: f32) {
        self.eval_ready = false;
        let mut node = Self::ROOT;

        loop {
            let n = &self.nodes[node];
            if n.is_leaf() {
                break;
            }
            let quadrant = n.quad.find_quadrant(pos);
            node = n.children + quadrant;
        }

        if self.nodes[node].is_empty() {
            self.nodes[node].pos = pos;
            self.nodes[node].mass = mass;
            return;
        }

        let (p, m) = (self.nodes[node].pos, self.nodes[node].mass);
        if pos == p {
            self.nodes[node].mass += mass;
            return;
        }

        loop {
            let children = self.subdivide(node);

            let quad = self.nodes[node].quad;
            let q1 = quad.find_quadrant(p);
            let q2 = quad.find_quadrant(pos);

            if q1 == q2 {
                node = children + q1;
            } else {
                let n1 = children + q1;
                let n2 = children + q2;

                self.nodes[n1].pos = p;
                self.nodes[n1].mass = m;
                self.nodes[n2].pos = pos;
                self.nodes[n2].mass = mass;
                return;
            }
        }
    }

    pub fn propagate(&mut self) {
        let num_nodes = self.nodes.len();
        assert!(num_nodes <= u32::MAX as usize);
        if self.collapsed.len() < num_nodes {
            self.collapsed.resize(num_nodes, 0);
        }

        for &node in self.parents.iter().rev() {
            let i = self.nodes[node].children;
            let c = &self.nodes[i..i + 4];

            let m0 = c[0].mass;
            let m1 = c[1].mass;
            let m2 = c[2].mass;
            let m3 = c[3].mass;

            let n0 = (m0 != 0.0) as u32;
            let n1 = (m1 != 0.0) as u32;
            let n2 = (m2 != 0.0) as u32;
            let n3 = (m3 != 0.0) as u32;
            let count = n0 + n1 + n2 + n3;

            if count == 1 {
                let only = if n0 != 0 {
                    0
                } else if n1 != 0 {
                    1
                } else if n2 != 0 {
                    2
                } else {
                    3
                };
                let only_pos = c[only].pos;
                let only_mass = c[only].mass;
                let only_is_branch = c[only].is_branch();
                let target = if only_is_branch {
                    self.collapsed[i + only]
                } else {
                    (i + only) as u32
                };
                self.collapsed[node] = target;
                let parent = &mut self.nodes[node];
                parent.pos = only_pos;
                parent.mass = only_mass;
            } else {
                let pos_sum = c[0].pos * m0 + c[1].pos * m1 + c[2].pos * m2 + c[3].pos * m3;
                let mass = m0 + m1 + m2 + m3;
                self.collapsed[node] = node as u32;
                let parent = &mut self.nodes[node];
                parent.pos = if mass != 0.0 {
                    pos_sum / mass
                } else {
                    Vec2::zero()
                };
                parent.mass = mass;
            }
        }

        self.build_eval_groups();
    }

    #[inline]
    fn collapsed_target(&self, idx: usize) -> usize {
        if self.nodes[idx].is_branch() {
            self.collapsed[idx] as usize
        } else {
            idx
        }
    }

    fn build_eval_groups(&mut self) {
        self.group_geom.clear();
        self.group_children.clear();
        self.build_stack.clear();
        self.eval_ready = true;

        if self.nodes.is_empty() || self.nodes[Self::ROOT].is_empty() {
            self.root_pos = Vec2::zero();
            self.root_mass = 0.0;
            self.root_size_sq = -1.0;
            return;
        }

        let root = self.collapsed_target(Self::ROOT);
        let rn = &self.nodes[root];
        self.root_pos = rn.pos;
        self.root_mass = rn.mass;
        if rn.is_leaf() {
            self.root_size_sq = -1.0;
            return;
        }
        self.root_size_sq = rn.quad.size * rn.quad.size;

        let est = self.parents.len() / 2 + 1;
        if self.group_geom.capacity() < est {
            self.group_geom.reserve(est);
            self.group_children.reserve(est);
        }

        self.build_stack.push((root, u32::MAX, 0));
        while let Some((node_idx, parent_g, parent_lane)) = self.build_stack.pop() {
            let g_idx = self.group_geom.len() as u32;
            if parent_g != u32::MAX {
                self.group_children[parent_g as usize][parent_lane as usize] = g_idx;
            }

            let base = self.nodes[node_idx].children;
            let mut pos_x = [0.0f32; 4];
            let mut pos_y = [0.0f32; 4];
            let mut mass = [0.0f32; 4];
            let mut size_sq = [-1.0f32; 4];
            let mut branch_nodes = [0usize; 4];
            let mut branch_lanes = [0u8; 4];
            let mut branch_count = 0usize;
            let mut lane = 0usize;

            for k in 0..4 {
                let raw_child = base + k;
                if self.nodes[raw_child].is_empty() {
                    continue;
                }
                let child_idx = self.collapsed_target(raw_child);
                let cn = &self.nodes[child_idx];
                pos_x[lane] = cn.pos.x;
                pos_y[lane] = cn.pos.y;
                mass[lane] = cn.mass;
                if cn.is_branch() {
                    size_sq[lane] = cn.quad.size * cn.quad.size;
                    branch_nodes[branch_count] = child_idx;
                    branch_lanes[branch_count] = lane as u8;
                    branch_count += 1;
                }
                lane += 1;
            }

            self.group_geom.push(GroupGeom {
                pos_x,
                pos_y,
                mass,
                size_sq,
            });
            self.group_children.push([0u32; 4]);

            for b in (0..branch_count).rev() {
                self.build_stack
                    .push((branch_nodes[b], g_idx, branch_lanes[b]));
            }
        }
    }

    #[cold]
    #[inline(never)]
    fn acc_fallback(&self, pos: Vec2) -> Vec2 {
        let mut acc = Vec2::zero();

        let mut node = Self::ROOT;
        loop {
            let n = &self.nodes[node];

            let d = n.pos - pos;
            let d_sq = d.mag_sq();

            if n.is_leaf() || n.quad.size * n.quad.size < d_sq * self.t_sq {
                let denom = (d_sq + self.e_sq) * d_sq.sqrt();
                acc += d * (n.mass / denom).min(f32::MAX);

                if n.next == 0 {
                    break;
                }
                node = n.next;
            } else {
                node = n.children;
            }
        }

        acc
    }

    #[cfg(target_arch = "x86_64")]
    #[inline]
    fn acc_groups(&self, pos: Vec2) -> Vec2 {
        // SAFETY: SSE2 is guaranteed on all x86_64 targets; all child indices in
        // `group_children` are bounded by `group_geom.len()` by construction.
        unsafe { self.acc_groups_from_sse2(pos, 0) }
    }

    #[cfg(target_arch = "x86_64")]
    #[inline]
    unsafe fn acc_groups_from_sse2(&self, pos: Vec2, start_group: u32) -> Vec2 {
        use std::arch::x86_64::*;

        let px = _mm_set1_ps(pos.x);
        let py = _mm_set1_ps(pos.y);
        let t_sq = _mm_set1_ps(self.t_sq);
        let e_sq = _mm_set1_ps(self.e_sq);
        let zero = _mm_setzero_ps();
        let max_f32 = _mm_set1_ps(f32::MAX);

        let mut acc_x = zero;
        let mut acc_y = zero;

        let mut stack = [std::mem::MaybeUninit::<u32>::uninit(); 64];
        stack[0].write(start_group);
        let mut top = 1usize;

        let geoms = self.group_geom.as_slice();
        let children_table = self.group_children.as_slice();

        while top > 0 {
            top -= 1;
            let g_idx = stack.get_unchecked(top).assume_init() as usize;
            let g = geoms.get_unchecked(g_idx);

            let dx = _mm_sub_ps(_mm_load_ps(g.pos_x.as_ptr()), px);
            let dy = _mm_sub_ps(_mm_load_ps(g.pos_y.as_ptr()), py);
            let d_sq = _mm_add_ps(_mm_mul_ps(dx, dx), _mm_mul_ps(dy, dy));
            let size_sq = _mm_load_ps(g.size_sq.as_ptr());

            let accept = _mm_cmplt_ps(size_sq, _mm_mul_ps(d_sq, t_sq));
            let open_bits = (_mm_movemask_ps(accept) ^ 0xF) as u32;

            if open_bits != 0 {
                if top + 4 > stack.len() {
                    return self.acc_groups_deep_sse2(pos, start_group);
                }
                let ch = children_table.get_unchecked(g_idx);
                let mut bits = open_bits;
                while bits != 0 {
                    let lane = bits.trailing_zeros() as usize;
                    bits &= bits - 1;
                    let child = *ch.get_unchecked(lane);
                    if child != 0 {
                        stack.get_unchecked_mut(top).write(child);
                        top += 1;
                    }
                }
            }

            if open_bits != 0xF {
                let mass = _mm_load_ps(g.mass.as_ptr());
                let valid = _mm_and_ps(
                    accept,
                    _mm_and_ps(_mm_cmpgt_ps(d_sq, zero), _mm_cmpneq_ps(mass, zero)),
                );
                let denom = _mm_mul_ps(_mm_add_ps(d_sq, e_sq), _mm_sqrt_ps(d_sq));
                let ratio = _mm_min_ps(_mm_div_ps(mass, denom), max_f32);
                let scale = _mm_and_ps(valid, ratio);
                acc_x = _mm_add_ps(acc_x, _mm_mul_ps(dx, scale));
                acc_y = _mm_add_ps(acc_y, _mm_mul_ps(dy, scale));
            }
        }

        let mut ax = [0.0f32; 4];
        let mut ay = [0.0f32; 4];
        _mm_storeu_ps(ax.as_mut_ptr(), acc_x);
        _mm_storeu_ps(ay.as_mut_ptr(), acc_y);
        Vec2::new(
            (ax[0] + ax[1]) + (ax[2] + ax[3]),
            (ay[0] + ay[1]) + (ay[2] + ay[3]),
        )
    }

    #[cfg(target_arch = "x86_64")]
    #[inline]
    #[target_feature(enable = "avx2,fma")]
    unsafe fn acc_groups_from_avx2(&self, pos: Vec2, start_group: u32) -> Vec2 {
        use std::arch::x86_64::*;

        let px = _mm_set1_ps(pos.x);
        let py = _mm_set1_ps(pos.y);
        let t_sq = _mm_set1_ps(self.t_sq);
        let e_sq = _mm_set1_ps(self.e_sq);
        let zero = _mm_setzero_ps();
        let max_f32 = _mm_set1_ps(f32::MAX);

        let mut acc_x = zero;
        let mut acc_y = zero;

        let mut stack = [std::mem::MaybeUninit::<u32>::uninit(); 64];
        stack[0].write(start_group);
        let mut top = 1usize;

        let geoms = self.group_geom.as_slice();
        let children_table = self.group_children.as_slice();

        while top > 0 {
            top -= 1;
            let g_idx = stack.get_unchecked(top).assume_init() as usize;
            let g = geoms.get_unchecked(g_idx);

            let dx = _mm_sub_ps(_mm_load_ps(g.pos_x.as_ptr()), px);
            let dy = _mm_sub_ps(_mm_load_ps(g.pos_y.as_ptr()), py);
            let d_sq = _mm_fmadd_ps(dx, dx, _mm_mul_ps(dy, dy));
            let size_sq = _mm_load_ps(g.size_sq.as_ptr());

            let accept = _mm_cmplt_ps(size_sq, _mm_mul_ps(d_sq, t_sq));
            let open_bits = (_mm_movemask_ps(accept) ^ 0xF) as u32;

            if open_bits != 0 {
                if top + 4 > stack.len() {
                    return self.acc_groups_deep_sse2(pos, start_group);
                }
                let ch = children_table.get_unchecked(g_idx);
                let mut bits = open_bits;
                while bits != 0 {
                    let lane = bits.trailing_zeros() as usize;
                    bits &= bits - 1;
                    let child = *ch.get_unchecked(lane);
                    if child != 0 {
                        stack.get_unchecked_mut(top).write(child);
                        top += 1;
                    }
                }
            }

            if open_bits != 0xF {
                let mass = _mm_load_ps(g.mass.as_ptr());
                let valid = _mm_and_ps(
                    accept,
                    _mm_and_ps(_mm_cmpgt_ps(d_sq, zero), _mm_cmpneq_ps(mass, zero)),
                );
                let denom = _mm_mul_ps(_mm_add_ps(d_sq, e_sq), _mm_sqrt_ps(d_sq));
                let ratio = _mm_min_ps(_mm_div_ps(mass, denom), max_f32);
                let scale = _mm_and_ps(valid, ratio);
                acc_x = _mm_fmadd_ps(dx, scale, acc_x);
                acc_y = _mm_fmadd_ps(dy, scale, acc_y);
            }
        }

        let mut ax = [0.0f32; 4];
        let mut ay = [0.0f32; 4];
        _mm_storeu_ps(ax.as_mut_ptr(), acc_x);
        _mm_storeu_ps(ay.as_mut_ptr(), acc_y);
        Vec2::new(
            (ax[0] + ax[1]) + (ax[2] + ax[3]),
            (ay[0] + ay[1]) + (ay[2] + ay[3]),
        )
    }

    #[cfg(target_arch = "x86_64")]
    #[cold]
    #[inline(never)]
    unsafe fn acc_groups_deep_sse2(&self, pos: Vec2, start_group: u32) -> Vec2 {
        use std::arch::x86_64::*;

        let px = _mm_set1_ps(pos.x);
        let py = _mm_set1_ps(pos.y);
        let t_sq = _mm_set1_ps(self.t_sq);
        let e_sq = _mm_set1_ps(self.e_sq);
        let zero = _mm_setzero_ps();
        let max_f32 = _mm_set1_ps(f32::MAX);

        let mut acc_x = zero;
        let mut acc_y = zero;

        let mut stack = vec![start_group];
        let geoms = self.group_geom.as_slice();
        let children_table = self.group_children.as_slice();

        while let Some(g_idx) = stack.pop() {
            let g_idx = g_idx as usize;
            let g = &geoms[g_idx];

            let dx = _mm_sub_ps(_mm_load_ps(g.pos_x.as_ptr()), px);
            let dy = _mm_sub_ps(_mm_load_ps(g.pos_y.as_ptr()), py);
            let d_sq = _mm_add_ps(_mm_mul_ps(dx, dx), _mm_mul_ps(dy, dy));
            let size_sq = _mm_load_ps(g.size_sq.as_ptr());

            let accept = _mm_cmplt_ps(size_sq, _mm_mul_ps(d_sq, t_sq));
            let open_bits = (_mm_movemask_ps(accept) ^ 0xF) as u32;

            if open_bits != 0 {
                let ch = &children_table[g_idx];
                let mut bits = open_bits;
                while bits != 0 {
                    let lane = bits.trailing_zeros() as usize;
                    bits &= bits - 1;
                    let child = ch[lane];
                    if child != 0 {
                        stack.push(child);
                    }
                }
            }

            if open_bits != 0xF {
                let mass = _mm_load_ps(g.mass.as_ptr());
                let valid = _mm_and_ps(
                    accept,
                    _mm_and_ps(_mm_cmpgt_ps(d_sq, zero), _mm_cmpneq_ps(mass, zero)),
                );
                let denom = _mm_mul_ps(_mm_add_ps(d_sq, e_sq), _mm_sqrt_ps(d_sq));
                let ratio = _mm_min_ps(_mm_div_ps(mass, denom), max_f32);
                let scale = _mm_and_ps(valid, ratio);
                acc_x = _mm_add_ps(acc_x, _mm_mul_ps(dx, scale));
                acc_y = _mm_add_ps(acc_y, _mm_mul_ps(dy, scale));
            }
        }

        let mut ax = [0.0f32; 4];
        let mut ay = [0.0f32; 4];
        _mm_storeu_ps(ax.as_mut_ptr(), acc_x);
        _mm_storeu_ps(ay.as_mut_ptr(), acc_y);
        Vec2::new(
            (ax[0] + ax[1]) + (ax[2] + ax[3]),
            (ay[0] + ay[1]) + (ay[2] + ay[3]),
        )
    }

    #[cfg(not(target_arch = "x86_64"))]
    fn acc_groups(&self, pos: Vec2) -> Vec2 {
        let px = f32x4::splat(pos.x);
        let py = f32x4::splat(pos.y);
        let t_sq = self.t_sq;
        let e_sq = f32x4::splat(self.e_sq);
        let max_f32 = f32x4::splat(f32::MAX);

        let mut acc_x = f32x4::ZERO;
        let mut acc_y = f32x4::ZERO;
        let mut stack = Vec::with_capacity(64);
        stack.push(0u32);

        let geoms = self.group_geom.as_slice();
        let children_table = self.group_children.as_slice();

        while let Some(g_idx) = stack.pop() {
            let g_idx = g_idx as usize;
            let g = &geoms[g_idx];

            let dx = f32x4::from(g.pos_x) - px;
            let dy = f32x4::from(g.pos_y) - py;
            let d_sq = dx * dx + dy * dy;
            let d_sq_arr = d_sq.to_array();

            let open0 = !(g.size_sq[0] < d_sq_arr[0] * t_sq);
            let open1 = !(g.size_sq[1] < d_sq_arr[1] * t_sq);
            let open2 = !(g.size_sq[2] < d_sq_arr[2] * t_sq);
            let open3 = !(g.size_sq[3] < d_sq_arr[3] * t_sq);
            let open_bits =
                (open0 as u8) | ((open1 as u8) << 1) | ((open2 as u8) << 2) | ((open3 as u8) << 3);

            if open_bits != 0 {
                let ch = children_table[g_idx];
                if open0 && ch[0] != 0 {
                    stack.push(ch[0]);
                }
                if open1 && ch[1] != 0 {
                    stack.push(ch[1]);
                }
                if open2 && ch[2] != 0 {
                    stack.push(ch[2]);
                }
                if open3 && ch[3] != 0 {
                    stack.push(ch[3]);
                }
            }

            if open_bits != 0b1111 {
                let v0 = !open0 && d_sq_arr[0] > 0.0 && g.mass[0] != 0.0;
                let v1 = !open1 && d_sq_arr[1] > 0.0 && g.mass[1] != 0.0;
                let v2 = !open2 && d_sq_arr[2] > 0.0 && g.mass[2] != 0.0;
                let v3 = !open3 && d_sq_arr[3] > 0.0 && g.mass[3] != 0.0;

                let denom = ((d_sq + e_sq) * d_sq.sqrt()).to_array();
                let safe_mass = f32x4::from([
                    if v0 { g.mass[0] } else { 0.0 },
                    if v1 { g.mass[1] } else { 0.0 },
                    if v2 { g.mass[2] } else { 0.0 },
                    if v3 { g.mass[3] } else { 0.0 },
                ]);
                let safe_denom = f32x4::from([
                    if v0 { denom[0] } else { 1.0 },
                    if v1 { denom[1] } else { 1.0 },
                    if v2 { denom[2] } else { 1.0 },
                    if v3 { denom[3] } else { 1.0 },
                ]);
                let scale = (safe_mass / safe_denom).min(max_f32);
                acc_x += dx * scale;
                acc_y += dy * scale;
            }
        }

        let ax = acc_x.to_array();
        let ay = acc_y.to_array();
        Vec2::new(
            (ax[0] + ax[1]) + (ax[2] + ax[3]),
            (ay[0] + ay[1]) + (ay[2] + ay[3]),
        )
    }

    pub fn acc(&self, pos: Vec2) -> Vec2 {
        if !self.eval_ready {
            return self.acc_fallback(pos);
        }
        if self.root_mass == 0.0 {
            return Vec2::zero();
        }

        let root_d = self.root_pos - pos;
        let root_d_sq = root_d.mag_sq();
        if self.root_size_sq < root_d_sq * self.t_sq || self.group_geom.is_empty() {
            if root_d_sq == 0.0 {
                return Vec2::zero();
            }
            let denom = (root_d_sq + self.e_sq) * root_d_sq.sqrt();
            return root_d * (self.root_mass / denom).min(f32::MAX);
        }

        self.acc_groups(pos)
    }

    /// Evaluate accelerations for bodies indexed by `order` (expected to be spatially ordered).
    pub(crate) fn acc_ordered_bodies(&self, bodies: &mut [Body], order: &[u32]) {
        if !self.eval_ready || self.root_mass == 0.0 || self.group_geom.is_empty() {
            for &idx in order {
                let b = &mut bodies[idx as usize];
                b.acc = self.acc(b.pos);
            }
            return;
        }

        #[cfg(target_arch = "x86_64")]
        {
            if std::arch::is_x86_feature_detected!("avx2")
                && std::arch::is_x86_feature_detected!("fma")
            {
                // SAFETY: AVX2 and FMA verified at runtime above.
                unsafe {
                    self.acc_ordered_bodies_avx2(bodies, order);
                }
                return;
            }
            // SAFETY: SSE2 is guaranteed on x86_64.
            unsafe {
                self.acc_ordered_bodies_sse2(bodies, order);
            }
        }

        #[cfg(not(target_arch = "x86_64"))]
        {
            for &idx in order {
                let b = &mut bodies[idx as usize];
                b.acc = self.acc(b.pos);
            }
        }
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2,fma")]
    unsafe fn acc_ordered_bodies_avx2(&self, bodies: &mut [Body], order: &[u32]) {
        use std::arch::x86_64::*;

        let t_sq = _mm256_set1_ps(self.t_sq);
        let e_sq = _mm256_set1_ps(self.e_sq);
        let zero = _mm256_setzero_ps();
        let max_f32 = _mm256_set1_ps(f32::MAX);
        let bit_lanes = _mm256_setr_epi32(1, 2, 4, 8, 16, 32, 64, 128);
        let root_px = _mm256_set1_ps(self.root_pos.x);
        let root_py = _mm256_set1_ps(self.root_pos.y);
        let root_mass = _mm256_set1_ps(self.root_mass);
        let root_size_sq = _mm256_set1_ps(self.root_size_sq);

        let geoms = self.group_geom.as_slice();
        let children_table = self.group_children.as_slice();

        let mut stack_g = [0u32; 128];
        let mut stack_m = [0u8; 128];

        let mut offset = 0usize;
        while offset + 8 <= order.len() {
            let chunk = &order[offset..offset + 8];
            offset += 8;
            let idx = [
                chunk[0] as usize,
                chunk[1] as usize,
                chunk[2] as usize,
                chunk[3] as usize,
                chunk[4] as usize,
                chunk[5] as usize,
                chunk[6] as usize,
                chunk[7] as usize,
            ];

            let pos = [
                bodies[idx[0]].pos,
                bodies[idx[1]].pos,
                bodies[idx[2]].pos,
                bodies[idx[3]].pos,
                bodies[idx[4]].pos,
                bodies[idx[5]].pos,
                bodies[idx[6]].pos,
                bodies[idx[7]].pos,
            ];

            let px = _mm256_setr_ps(
                pos[0].x, pos[1].x, pos[2].x, pos[3].x, pos[4].x, pos[5].x, pos[6].x, pos[7].x,
            );
            let py = _mm256_setr_ps(
                pos[0].y, pos[1].y, pos[2].y, pos[3].y, pos[4].y, pos[5].y, pos[6].y, pos[7].y,
            );

            let mut acc_x = zero;
            let mut acc_y = zero;
            let mut extra = [Vec2::zero(); 8];

            let rdx = _mm256_sub_ps(root_px, px);
            let rdy = _mm256_sub_ps(root_py, py);
            let rd_sq = _mm256_fmadd_ps(rdx, rdx, _mm256_mul_ps(rdy, rdy));
            let raccept = _mm256_cmp_ps::<_CMP_LT_OQ>(root_size_sq, _mm256_mul_ps(rd_sq, t_sq));
            let raccept_bits = _mm256_movemask_ps(raccept) as u8;
            let ropen_bits = !raccept_bits;

            if raccept_bits != 0 {
                let valid = _mm256_and_ps(raccept, _mm256_cmp_ps::<_CMP_GT_OQ>(rd_sq, zero));
                let denom = _mm256_mul_ps(_mm256_add_ps(rd_sq, e_sq), _mm256_sqrt_ps(rd_sq));
                let scale = _mm256_and_ps(
                    valid,
                    _mm256_min_ps(_mm256_div_ps(root_mass, denom), max_f32),
                );
                acc_x = _mm256_fmadd_ps(rdx, scale, acc_x);
                acc_y = _mm256_fmadd_ps(rdy, scale, acc_y);
            }

            let mut overflowed = false;
            if ropen_bits != 0 {
                stack_g[0] = 0;
                stack_m[0] = ropen_bits;
                let mut top = 1usize;

                while top > 0 {
                    top -= 1;
                    let g_idx = *stack_g.get_unchecked(top) as usize;
                    let active_mask = *stack_m.get_unchecked(top);

                    if active_mask.count_ones() <= 3 {
                        let mut bits = active_mask;
                        while bits != 0 {
                            let lane = bits.trailing_zeros() as usize;
                            bits &= bits - 1;
                            extra[lane] += self.acc_groups_from_avx2(pos[lane], g_idx as u32);
                        }
                        continue;
                    }

                    let g = geoms.get_unchecked(g_idx);
                    let ch = children_table.get_unchecked(g_idx);

                    let active_vec = _mm256_castsi256_ps(_mm256_cmpeq_epi32(
                        _mm256_and_si256(_mm256_set1_epi32(active_mask as i32), bit_lanes),
                        bit_lanes,
                    ));

                    for c in 0..4 {
                        let cm = *g.mass.get_unchecked(c);
                        if cm == 0.0 {
                            break;
                        }
                        let dx = _mm256_sub_ps(_mm256_set1_ps(*g.pos_x.get_unchecked(c)), px);
                        let dy = _mm256_sub_ps(_mm256_set1_ps(*g.pos_y.get_unchecked(c)), py);
                        let d_sq = _mm256_fmadd_ps(dx, dx, _mm256_mul_ps(dy, dy));
                        let c_size_sq = *g.size_sq.get_unchecked(c);

                        if c_size_sq < 0.0 {
                            let valid =
                                _mm256_and_ps(active_vec, _mm256_cmp_ps::<_CMP_GT_OQ>(d_sq, zero));
                            let denom =
                                _mm256_mul_ps(_mm256_add_ps(d_sq, e_sq), _mm256_sqrt_ps(d_sq));
                            let scale = _mm256_and_ps(
                                valid,
                                _mm256_min_ps(_mm256_div_ps(_mm256_set1_ps(cm), denom), max_f32),
                            );
                            acc_x = _mm256_fmadd_ps(dx, scale, acc_x);
                            acc_y = _mm256_fmadd_ps(dy, scale, acc_y);
                        } else {
                            let accept = _mm256_cmp_ps::<_CMP_LT_OQ>(
                                _mm256_set1_ps(c_size_sq),
                                _mm256_mul_ps(d_sq, t_sq),
                            );
                            let accept_bits = (_mm256_movemask_ps(accept) as u8) & active_mask;
                            let open_bits = active_mask & !accept_bits;

                            if open_bits != 0 {
                                let child = *ch.get_unchecked(c);
                                if child != 0 {
                                    if top >= stack_g.len() {
                                        overflowed = true;
                                        break;
                                    }
                                    *stack_g.get_unchecked_mut(top) = child;
                                    *stack_m.get_unchecked_mut(top) = open_bits;
                                    top += 1;
                                }
                            }

                            if accept_bits != 0 {
                                let valid = _mm256_and_ps(
                                    _mm256_and_ps(accept, active_vec),
                                    _mm256_cmp_ps::<_CMP_GT_OQ>(d_sq, zero),
                                );
                                let denom =
                                    _mm256_mul_ps(_mm256_add_ps(d_sq, e_sq), _mm256_sqrt_ps(d_sq));
                                let scale = _mm256_and_ps(
                                    valid,
                                    _mm256_min_ps(
                                        _mm256_div_ps(_mm256_set1_ps(cm), denom),
                                        max_f32,
                                    ),
                                );
                                acc_x = _mm256_fmadd_ps(dx, scale, acc_x);
                                acc_y = _mm256_fmadd_ps(dy, scale, acc_y);
                            }
                        }
                    }

                    if overflowed {
                        break;
                    }
                }
            }

            if overflowed {
                for &i in &idx {
                    let b = &mut bodies[i];
                    b.acc = self.acc(b.pos);
                }
            } else {
                let mut ax = [0.0f32; 8];
                let mut ay = [0.0f32; 8];
                _mm256_storeu_ps(ax.as_mut_ptr(), acc_x);
                _mm256_storeu_ps(ay.as_mut_ptr(), acc_y);
                for lane in 0..8 {
                    bodies[idx[lane]].acc = Vec2::new(ax[lane], ay[lane]) + extra[lane];
                }
            }
        }

        for &idx in &order[offset..] {
            let b = &mut bodies[idx as usize];
            b.acc = self.acc(b.pos);
        }
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "sse2")]
    unsafe fn acc_ordered_bodies_sse2(&self, bodies: &mut [Body], order: &[u32]) {
        use std::arch::x86_64::*;

        let t_sq = _mm_set1_ps(self.t_sq);
        let e_sq = _mm_set1_ps(self.e_sq);
        let zero = _mm_setzero_ps();
        let max_f32 = _mm_set1_ps(f32::MAX);
        let bit_lanes = _mm_setr_epi32(1, 2, 4, 8);
        let root_px = _mm_set1_ps(self.root_pos.x);
        let root_py = _mm_set1_ps(self.root_pos.y);
        let root_mass = _mm_set1_ps(self.root_mass);
        let root_size_sq = _mm_set1_ps(self.root_size_sq);

        let geoms = self.group_geom.as_slice();
        let children_table = self.group_children.as_slice();

        let mut stack_g = [0u32; 128];
        let mut stack_m = [0u8; 128];

        let mut offset = 0usize;
        while offset + 4 <= order.len() {
            let chunk = &order[offset..offset + 4];
            offset += 4;
            let idx = [
                chunk[0] as usize,
                chunk[1] as usize,
                chunk[2] as usize,
                chunk[3] as usize,
            ];

            let pos = [
                bodies[idx[0]].pos,
                bodies[idx[1]].pos,
                bodies[idx[2]].pos,
                bodies[idx[3]].pos,
            ];

            let px = _mm_setr_ps(pos[0].x, pos[1].x, pos[2].x, pos[3].x);
            let py = _mm_setr_ps(pos[0].y, pos[1].y, pos[2].y, pos[3].y);

            let mut acc_x = zero;
            let mut acc_y = zero;
            let mut extra = [Vec2::zero(); 4];

            let rdx = _mm_sub_ps(root_px, px);
            let rdy = _mm_sub_ps(root_py, py);
            let rd_sq = _mm_add_ps(_mm_mul_ps(rdx, rdx), _mm_mul_ps(rdy, rdy));
            let raccept = _mm_cmplt_ps(root_size_sq, _mm_mul_ps(rd_sq, t_sq));
            let raccept_bits = _mm_movemask_ps(raccept) as u8;
            let ropen_bits = (!raccept_bits) & 0xF;

            if raccept_bits != 0 {
                let valid = _mm_and_ps(raccept, _mm_cmpgt_ps(rd_sq, zero));
                let denom = _mm_mul_ps(_mm_add_ps(rd_sq, e_sq), _mm_sqrt_ps(rd_sq));
                let scale = _mm_and_ps(valid, _mm_min_ps(_mm_div_ps(root_mass, denom), max_f32));
                acc_x = _mm_add_ps(acc_x, _mm_mul_ps(rdx, scale));
                acc_y = _mm_add_ps(acc_y, _mm_mul_ps(rdy, scale));
            }

            let mut overflowed = false;
            if ropen_bits != 0 {
                stack_g[0] = 0;
                stack_m[0] = ropen_bits;
                let mut top = 1usize;

                while top > 0 {
                    top -= 1;
                    let g_idx = *stack_g.get_unchecked(top) as usize;
                    let active_mask = *stack_m.get_unchecked(top);

                    if active_mask.count_ones() <= 1 {
                        let lane = active_mask.trailing_zeros() as usize;
                        extra[lane] += self.acc_groups_from_sse2(pos[lane], g_idx as u32);
                        continue;
                    }

                    let g = geoms.get_unchecked(g_idx);
                    let ch = children_table.get_unchecked(g_idx);

                    let active_vec = _mm_castsi128_ps(_mm_cmpeq_epi32(
                        _mm_and_si128(_mm_set1_epi32(active_mask as i32), bit_lanes),
                        bit_lanes,
                    ));

                    for c in 0..4 {
                        let cm = *g.mass.get_unchecked(c);
                        if cm == 0.0 {
                            break;
                        }
                        let dx = _mm_sub_ps(_mm_set1_ps(*g.pos_x.get_unchecked(c)), px);
                        let dy = _mm_sub_ps(_mm_set1_ps(*g.pos_y.get_unchecked(c)), py);
                        let d_sq = _mm_add_ps(_mm_mul_ps(dx, dx), _mm_mul_ps(dy, dy));
                        let c_size_sq = *g.size_sq.get_unchecked(c);

                        if c_size_sq < 0.0 {
                            let valid = _mm_and_ps(active_vec, _mm_cmpgt_ps(d_sq, zero));
                            let denom = _mm_mul_ps(_mm_add_ps(d_sq, e_sq), _mm_sqrt_ps(d_sq));
                            let scale = _mm_and_ps(
                                valid,
                                _mm_min_ps(_mm_div_ps(_mm_set1_ps(cm), denom), max_f32),
                            );
                            acc_x = _mm_add_ps(acc_x, _mm_mul_ps(dx, scale));
                            acc_y = _mm_add_ps(acc_y, _mm_mul_ps(dy, scale));
                        } else {
                            let accept =
                                _mm_cmplt_ps(_mm_set1_ps(c_size_sq), _mm_mul_ps(d_sq, t_sq));
                            let accept_bits = (_mm_movemask_ps(accept) as u8) & active_mask;
                            let open_bits = active_mask & !accept_bits;

                            if open_bits != 0 {
                                let child = *ch.get_unchecked(c);
                                if child != 0 {
                                    if top >= stack_g.len() {
                                        overflowed = true;
                                        break;
                                    }
                                    *stack_g.get_unchecked_mut(top) = child;
                                    *stack_m.get_unchecked_mut(top) = open_bits;
                                    top += 1;
                                }
                            }

                            if accept_bits != 0 {
                                let valid = _mm_and_ps(
                                    _mm_and_ps(accept, active_vec),
                                    _mm_cmpgt_ps(d_sq, zero),
                                );
                                let denom = _mm_mul_ps(_mm_add_ps(d_sq, e_sq), _mm_sqrt_ps(d_sq));
                                let scale = _mm_and_ps(
                                    valid,
                                    _mm_min_ps(_mm_div_ps(_mm_set1_ps(cm), denom), max_f32),
                                );
                                acc_x = _mm_add_ps(acc_x, _mm_mul_ps(dx, scale));
                                acc_y = _mm_add_ps(acc_y, _mm_mul_ps(dy, scale));
                            }
                        }
                    }

                    if overflowed {
                        break;
                    }
                }
            }

            if overflowed {
                for &i in &idx {
                    let b = &mut bodies[i];
                    b.acc = self.acc(b.pos);
                }
            } else {
                let mut ax = [0.0f32; 4];
                let mut ay = [0.0f32; 4];
                _mm_storeu_ps(ax.as_mut_ptr(), acc_x);
                _mm_storeu_ps(ay.as_mut_ptr(), acc_y);
                for lane in 0..4 {
                    bodies[idx[lane]].acc = Vec2::new(ax[lane], ay[lane]) + extra[lane];
                }
            }
        }

        for &idx in &order[offset..] {
            let b = &mut bodies[idx as usize];
            b.acc = self.acc(b.pos);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::utils;

    fn reference_acc_tree(qt: &Quadtree, pos: Vec2) -> Vec2 {
        let mut acc = Vec2::zero();
        let mut node = Quadtree::ROOT;
        loop {
            let n = &qt.nodes[node];
            let d = n.pos - pos;
            let d_sq = d.mag_sq();

            if n.is_leaf() || n.quad.size * n.quad.size < d_sq * qt.t_sq {
                let denom = (d_sq + qt.e_sq) * d_sq.sqrt();
                acc += d * (n.mass / denom).min(f32::MAX);

                if n.next == 0 {
                    break;
                }
                node = n.next;
            } else {
                node = n.children;
            }
        }
        acc
    }

    fn direct_nbody_acc(bodies: &[Body], pos: Vec2, e_sq: f32) -> Vec2 {
        let mut acc = Vec2::zero();
        for b in bodies {
            let d = b.pos - pos;
            let d_sq = d.mag_sq();
            let denom = (d_sq + e_sq) * d_sq.sqrt();
            acc += d * (b.mass / denom).min(f32::MAX);
        }
        acc
    }

    fn assert_vec_close(actual: Vec2, expected: Vec2, rel_tol: f32, abs_tol: f32, ctx: &str) {
        assert!(
            actual.x.is_finite() && actual.y.is_finite(),
            "{ctx}: non-finite actual {actual:?}"
        );
        let diff = (actual.x - expected.x).hypot(actual.y - expected.y);
        let mag = expected.x.hypot(expected.y);
        assert!(
            diff <= abs_tol.max(rel_tol * mag),
            "{ctx}: actual={actual:?} expected={expected:?} diff={diff:e} mag={mag:e}"
        );
    }

    fn build_tree(bodies: &[Body], theta: f32, epsilon: f32) -> Quadtree {
        let mut qt = Quadtree::new(theta, epsilon);
        let quad = Quad::new_containing(bodies);
        qt.clear(quad);
        for b in bodies {
            qt.insert(b.pos, b.mass);
        }
        qt.propagate();
        qt
    }

    #[test]
    fn subdivide_matches_into_quadrant() {
        let q = Quad {
            center: Vec2::new(-12.5, 37.25),
            size: 128.0,
        };
        let sub = q.subdivide();
        for (i, child) in sub.iter().enumerate() {
            let expected = q.into_quadrant(i);
            assert_eq!(child.center, expected.center);
            assert_eq!(child.size, expected.size);
        }
    }

    #[test]
    fn empty_quadtree_returns_zero_acc() {
        let mut qt = Quadtree::new(1.0, 1.0);
        qt.clear(Quad {
            center: Vec2::zero(),
            size: 10.0,
        });
        assert_eq!(qt.acc(Vec2::zero()), Vec2::zero());
        assert_eq!(qt.acc(Vec2::new(3.0, -4.0)), Vec2::zero());

        qt.propagate();
        assert_eq!(qt.acc(Vec2::zero()), Vec2::zero());
        assert_eq!(qt.acc(Vec2::new(3.0, -4.0)), Vec2::zero());
    }

    #[test]
    fn single_body_self_and_remote_acc() {
        let body = Body::new(Vec2::new(2.0, -3.0), Vec2::zero(), 5.0, 1.0);
        let qt = build_tree(&[body], 1.0, 1.0);

        assert_eq!(qt.acc(body.pos), Vec2::zero());

        let query = Vec2::new(-1.0, 1.0);
        let expected = direct_nbody_acc(&[body], query, qt.e_sq);
        assert_vec_close(qt.acc(query), expected, 1e-6, 1e-6, "single body remote");
    }

    #[test]
    fn coincident_bodies_merge_mass() {
        let pos = Vec2::new(4.0, -2.0);
        let mut bodies = vec![
            Body::new(pos, Vec2::zero(), 2.5, 1.0),
            Body::new(pos, Vec2::zero(), 3.5, 1.0),
            Body::new(Vec2::new(-4.0, 2.0), Vec2::zero(), 1.5, 1.0),
        ];
        let qt = build_tree(&bodies, 0.5, 1.0);

        for b in &bodies {
            let expected = reference_acc_tree(&qt, b.pos);
            assert_vec_close(qt.acc(b.pos), expected, 1e-6, 1e-6, "coincident acc");
        }

        let order: Vec<u32> = (0..bodies.len() as u32).collect();
        qt.acc_ordered_bodies(&mut bodies, &order);
        for b in &bodies {
            let expected = reference_acc_tree(&qt, b.pos);
            assert_vec_close(b.acc, expected, 1e-6, 1e-6, "coincident ordered");
        }
    }

    #[test]
    fn theta_zero_matches_direct_nbody() {
        let mut bodies = utils::uniform_disc(128);
        let qt = build_tree(&bodies, 0.0, 1.0);

        for (i, b) in bodies.iter().enumerate() {
            let expected = direct_nbody_acc(&bodies, b.pos, qt.e_sq);
            let actual = qt.acc(b.pos);
            assert_vec_close(actual, expected, 1e-5, 1e-4, &format!("theta=0 acc[{i}]"));
        }

        let order: Vec<u32> = (0..bodies.len() as u32).collect();
        qt.acc_ordered_bodies(&mut bodies, &order);
        for (i, b) in bodies.iter().enumerate() {
            let expected = direct_nbody_acc(&bodies, b.pos, qt.e_sq);
            assert_vec_close(
                b.acc,
                expected,
                1e-5,
                1e-4,
                &format!("theta=0 ordered[{i}]"),
            );
        }
    }

    #[test]
    fn parity_with_reference_tree_across_theta_and_epsilon() {
        let base_bodies = utils::uniform_disc(512);
        let order: Vec<u32> = (0..base_bodies.len() as u32).collect();

        for &(theta, epsilon) in &[(0.0, 1.0), (0.5, 1.0), (1.0, 1.0), (1.0, 0.0), (1.5, 0.25)] {
            let qt = build_tree(&base_bodies, theta, epsilon);
            let expected: Vec<Vec2> = base_bodies
                .iter()
                .map(|b| reference_acc_tree(&qt, b.pos))
                .collect();

            for (i, b) in base_bodies.iter().enumerate() {
                let actual = qt.acc(b.pos);
                assert_vec_close(
                    actual,
                    expected[i],
                    1e-5,
                    1e-4,
                    &format!("acc theta={theta} eps={epsilon} i={i}"),
                );
            }

            let mut pkt_bodies = base_bodies.clone();
            qt.acc_ordered_bodies(&mut pkt_bodies, &order);
            for (i, b) in pkt_bodies.iter().enumerate() {
                assert_vec_close(
                    b.acc,
                    expected[i],
                    1e-5,
                    1e-4,
                    &format!("ordered theta={theta} eps={epsilon} i={i}"),
                );
            }

            #[cfg(target_arch = "x86_64")]
            {
                let mut sse_bodies = base_bodies.clone();
                unsafe {
                    qt.acc_ordered_bodies_sse2(&mut sse_bodies, &order);
                }
                for (i, b) in sse_bodies.iter().enumerate() {
                    assert_vec_close(
                        b.acc,
                        expected[i],
                        1e-5,
                        1e-4,
                        &format!("sse2_ordered theta={theta} eps={epsilon} i={i}"),
                    );
                }
            }
        }
    }

    #[test]
    fn unpropagated_acc_uses_fallback() {
        let bodies = utils::uniform_disc(32);
        let mut qt = Quadtree::new(1.0, 1.0);
        qt.clear(Quad::new_containing(&bodies));
        for b in &bodies {
            qt.insert(b.pos, b.mass);
        }
        for b in &bodies {
            assert_eq!(qt.acc(b.pos), reference_acc_tree(&qt, b.pos));
        }
    }

    #[test]
    fn mutating_t_sq_after_propagate_is_respected() {
        let bodies = utils::uniform_disc(128);
        let mut qt = build_tree(&bodies, 1.0, 1.0);
        qt.t_sq = 0.25;
        for (i, b) in bodies.iter().enumerate() {
            assert_vec_close(
                qt.acc(b.pos),
                reference_acc_tree(&qt, b.pos),
                1e-5,
                1e-4,
                &format!("mutated t_sq i={i}"),
            );
        }
    }

    #[test]
    fn deep_tree_matches_reference() {
        let mut bodies = Vec::new();
        for k in 0..22 {
            let s = 2.0f32.powi(-k);
            bodies.push(Body::new(Vec2::new(s, 0.0), Vec2::zero(), 1.0, 0.1));
            bodies.push(Body::new(Vec2::new(0.0, s), Vec2::zero(), 1.0, 0.1));
            bodies.push(Body::new(Vec2::new(-s, s), Vec2::zero(), 1.0, 0.1));
        }
        let mut qt_bodies = bodies.clone();
        let qt = build_tree(&bodies, 0.0, 1e-3);
        for (i, b) in bodies.iter().enumerate() {
            let expected = reference_acc_tree(&qt, b.pos);
            assert_vec_close(
                qt.acc(b.pos),
                expected,
                1e-4,
                1e-3,
                &format!("deep acc {i}"),
            );
        }
        let order: Vec<u32> = (0..qt_bodies.len() as u32).collect();
        qt.acc_ordered_bodies(&mut qt_bodies, &order);
        for (i, b) in qt_bodies.iter().enumerate() {
            let expected = reference_acc_tree(&qt, b.pos);
            assert_vec_close(b.acc, expected, 1e-4, 1e-3, &format!("deep ordered {i}"));
        }
    }

    #[test]
    fn nan_query_does_not_panic() {
        let single = [Body::new(Vec2::new(1.0, 2.0), Vec2::zero(), 1.0, 1.0)];
        let qt1 = build_tree(&single, 1.0, 1.0);
        let _ = qt1.acc(Vec2::new(f32::NAN, 0.0));

        let many = utils::uniform_disc(32);
        let qt2 = build_tree(&many, 1.0, 1.0);
        let _ = qt2.acc(Vec2::new(f32::NAN, f32::NAN));
    }
}
