use crate::{
    body::Body,
    quadtree::{Quad, Quadtree},
    utils,
};

use broccoli::aabb::Rect;
use ultraviolet::Vec2;

#[inline]
fn spread_bits_u8(v: u8) -> u16 {
    let mut x = v as u16;
    x = (x | (x << 4)) & 0x0F0F;
    x = (x | (x << 2)) & 0x3333;
    x = (x | (x << 1)) & 0x5555;
    x
}

#[inline]
fn morton16(x: u8, y: u8) -> u16 {
    spread_bits_u8(x) | (spread_bits_u8(y) << 1)
}

pub struct Simulation {
    pub dt: f32,
    pub frame: usize,
    pub bodies: Vec<Body>,
    pub quadtree: Quadtree,
    rects: Vec<(Rect<f32>, usize)>,
    morton_pairs: Vec<(u16, u32)>,
    morton_tmp: Vec<(u16, u32)>,
    order: Vec<u32>,
}

impl Simulation {
    pub fn new() -> Self {
        let dt = 0.05;
        let n = 100000;
        let theta = 1.0;
        let epsilon = 1.0;

        let bodies: Vec<Body> = utils::uniform_disc(n);
        let quadtree = Quadtree::new(theta, epsilon);
        let rects = Vec::with_capacity(n);

        Self {
            dt,
            frame: 0,
            bodies,
            quadtree,
            rects,
            morton_pairs: Vec::new(),
            morton_tmp: Vec::new(),
            order: Vec::new(),
        }
    }

    pub fn step(&mut self) {
        self.iterate();
        self.collide();
        self.attract();
        self.frame += 1;
    }

    fn build_spatial_order(&mut self, quad: Quad) {
        let n = self.bodies.len();
        self.morton_pairs.clear();
        self.morton_pairs.reserve(n);
        self.morton_tmp.resize(n, (0, 0));
        self.order.resize(n, 0);

        let half = quad.size * 0.5;
        let min_x = quad.center.x - half;
        let min_y = quad.center.y - half;
        let inv_size = if quad.size > 0.0 {
            255.0 / quad.size
        } else {
            0.0
        };

        let mut counts_lo = [0u32; 256];
        let mut counts_hi = [0u32; 256];

        for (i, body) in self.bodies.iter().enumerate() {
            let qx = ((body.pos.x - min_x) * inv_size).clamp(0.0, 255.0) as u8;
            let qy = ((body.pos.y - min_y) * inv_size).clamp(0.0, 255.0) as u8;
            let key = morton16(qx, qy);
            counts_lo[(key & 0xFF) as usize] += 1;
            counts_hi[(key >> 8) as usize] += 1;
            self.morton_pairs.push((key, i as u32));
        }

        let mut sum_lo = 0u32;
        let mut sum_hi = 0u32;
        for b in 0..256 {
            let c_lo = counts_lo[b];
            counts_lo[b] = sum_lo;
            sum_lo += c_lo;

            let c_hi = counts_hi[b];
            counts_hi[b] = sum_hi;
            sum_hi += c_hi;
        }

        for &(key, idx) in &self.morton_pairs {
            let bucket = (key & 0xFF) as usize;
            let dst = counts_lo[bucket] as usize;
            counts_lo[bucket] = (dst + 1) as u32;
            self.morton_tmp[dst] = (key, idx);
        }

        for &(key, idx) in &self.morton_tmp {
            let bucket = (key >> 8) as usize;
            let dst = counts_hi[bucket] as usize;
            counts_hi[bucket] = (dst + 1) as u32;
            self.order[dst] = idx;
        }
    }

    pub fn attract(&mut self) {
        let quad = Quad::new_containing(&self.bodies);
        self.quadtree.clear(quad);

        if self.bodies.len() >= 16 && self.bodies.len() <= u32::MAX as usize {
            self.build_spatial_order(quad);

            for &idx in &self.order {
                let body = &self.bodies[idx as usize];
                self.quadtree.insert(body.pos, body.mass);
            }

            self.quadtree.propagate();
            self.quadtree
                .acc_ordered_bodies(&mut self.bodies, &self.order);
        } else {
            for body in &self.bodies {
                self.quadtree.insert(body.pos, body.mass);
            }

            self.quadtree.propagate();

            for body in &mut self.bodies {
                body.acc = self.quadtree.acc(body.pos);
            }
        }
    }

    pub fn iterate(&mut self) {
        for body in &mut self.bodies {
            body.update(self.dt);
        }
    }

    pub fn collide(&mut self) {
        self.rects.clear();
        self.rects
            .extend(self.bodies.iter().enumerate().map(|(index, body)| {
                let pos = body.pos;
                let radius = body.radius;
                (
                    Rect::new(
                        pos.x - radius,
                        pos.x + radius,
                        pos.y - radius,
                        pos.y + radius,
                    ),
                    index,
                )
            }));

        let bodies = &mut self.bodies;
        let mut broccoli = broccoli::Tree::new(&mut self.rects);

        broccoli.find_colliding_pairs(|i, j| {
            let i = *i.unpack_inner();
            let j = *j.unpack_inner();

            Self::resolve_bodies(bodies, i, j);
        });
    }

    fn resolve_bodies(bodies: &mut [Body], i: usize, j: usize) {
        let b1 = &bodies[i];
        let b2 = &bodies[j];

        let p1 = b1.pos;
        let p2 = b2.pos;

        let r1 = b1.radius;
        let r2 = b2.radius;

        let d = p2 - p1;
        let r = r1 + r2;
        let d_sq = d.mag_sq();
        let r_sq = r * r;

        if d_sq > r_sq {
            return;
        }

        let v1 = b1.vel;
        let v2 = b2.vel;

        let v = v2 - v1;

        let d_dot_v = d.dot(v);

        let m1 = b1.mass;
        let m2 = b2.mass;
        let inv_m = 1.0 / (m1 + m2);

        let weight1 = m2 * inv_m;
        let weight2 = m1 * inv_m;

        if d_dot_v >= 0.0 && d != Vec2::zero() {
            let tmp = d * (r / d_sq.sqrt() - 1.0);
            bodies[i].pos -= weight1 * tmp;
            bodies[j].pos += weight2 * tmp;
            return;
        }

        let v_sq = v.mag_sq();

        let t = (d_dot_v + (d_dot_v * d_dot_v - v_sq * (d_sq - r_sq)).max(0.0).sqrt()) / v_sq;

        bodies[i].pos -= v1 * t;
        bodies[j].pos -= v2 * t;

        let p1 = bodies[i].pos;
        let p2 = bodies[j].pos;
        let d = p2 - p1;
        let d_dot_v = d.dot(v);
        let d_sq = d.mag_sq();

        let tmp = d * (1.5 * d_dot_v / d_sq);
        let v1 = v1 + tmp * weight1;
        let v2 = v2 - tmp * weight2;

        bodies[i].vel = v1;
        bodies[j].vel = v2;
        bodies[i].pos += v1 * t;
        bodies[j].pos += v2 * t;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn reference_resolve(bodies: &mut [Body], i: usize, j: usize) {
        let b1 = &bodies[i];
        let b2 = &bodies[j];
        let p1 = b1.pos;
        let p2 = b2.pos;
        let r1 = b1.radius;
        let r2 = b2.radius;

        let d = p2 - p1;
        let r = r1 + r2;
        if d.mag_sq() > r * r {
            return;
        }

        let v1 = b1.vel;
        let v2 = b2.vel;
        let v = v2 - v1;
        let d_dot_v = d.dot(v);

        let m1 = b1.mass;
        let m2 = b2.mass;
        let weight1 = m2 / (m1 + m2);
        let weight2 = m1 / (m1 + m2);

        if d_dot_v >= 0.0 && d != Vec2::zero() {
            let tmp = d * (r / d.mag() - 1.0);
            bodies[i].pos -= weight1 * tmp;
            bodies[j].pos += weight2 * tmp;
            return;
        }

        let v_sq = v.mag_sq();
        let d_sq = d.mag_sq();
        let r_sq = r * r;
        let t = (d_dot_v + (d_dot_v * d_dot_v - v_sq * (d_sq - r_sq)).max(0.0).sqrt()) / v_sq;

        bodies[i].pos -= v1 * t;
        bodies[j].pos -= v2 * t;

        let p1 = bodies[i].pos;
        let p2 = bodies[j].pos;
        let d = p2 - p1;
        let d_dot_v = d.dot(v);
        let d_sq = d.mag_sq();

        let tmp = d * (1.5 * d_dot_v / d_sq);
        let v1 = v1 + tmp * weight1;
        let v2 = v2 - tmp * weight2;

        bodies[i].vel = v1;
        bodies[j].vel = v2;
        bodies[i].pos += v1 * t;
        bodies[j].pos += v2 * t;
    }

    fn reference_step(bodies: &mut [Body], dt: f32, theta: f32, epsilon: f32) {
        for body in bodies.iter_mut() {
            body.update(dt);
        }

        let mut rects = bodies
            .iter()
            .enumerate()
            .map(|(index, body)| {
                let pos = body.pos;
                let radius = body.radius;
                let min = pos - Vec2::one() * radius;
                let max = pos + Vec2::one() * radius;
                (Rect::new(min.x, max.x, min.y, max.y), index)
            })
            .collect::<Vec<_>>();
        let mut tree = broccoli::Tree::new(&mut rects);
        tree.find_colliding_pairs(|i, j| {
            let i = *i.unpack_inner();
            let j = *j.unpack_inner();
            reference_resolve(bodies, i, j);
        });

        let mut qt = Quadtree::new(theta, epsilon);
        let quad = Quad::new_containing(bodies);
        qt.clear(quad);
        for body in bodies.iter() {
            qt.insert(body.pos, body.mass);
        }
        qt.propagate();
        for body in bodies.iter_mut() {
            let mut acc = Vec2::zero();
            let mut node = Quadtree::ROOT;
            loop {
                let n = &qt.nodes[node];
                let d = n.pos - body.pos;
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
            body.acc = acc;
        }
    }

    fn sim_with(bodies: Vec<Body>, dt: f32, theta: f32, epsilon: f32) -> Simulation {
        Simulation {
            dt,
            frame: 0,
            bodies,
            quadtree: Quadtree::new(theta, epsilon),
            rects: Vec::new(),
            morton_pairs: Vec::new(),
            morton_tmp: Vec::new(),
            order: Vec::new(),
        }
    }

    fn assert_bodies_close(actual: &[Body], expected: &[Body], tol: f32, ctx: &str) {
        assert_eq!(actual.len(), expected.len());
        for (i, (a, e)) in actual.iter().zip(expected.iter()).enumerate() {
            for (name, u, v) in [
                ("pos", a.pos, e.pos),
                ("vel", a.vel, e.vel),
                ("acc", a.acc, e.acc),
            ] {
                assert!(
                    u.x.is_finite() && u.y.is_finite(),
                    "{ctx} body {i} {name} non-finite: {u:?}"
                );
                let err = (u.x - v.x).hypot(u.y - v.y);
                let scale = v.x.hypot(v.y).max(1.0);
                assert!(
                    err <= tol * scale,
                    "{ctx} body {i} {name}: actual={u:?} expected={v:?} err={err:e}"
                );
            }
        }
    }

    #[test]
    fn simulation_step_empty_and_single_body() {
        let mut empty = sim_with(Vec::new(), 0.05, 1.0, 1.0);
        empty.step();
        assert_eq!(empty.frame, 1);
        assert!(empty.bodies.is_empty());

        let init = vec![Body::new(
            Vec2::new(1.0, 2.0),
            Vec2::new(0.5, -0.25),
            10.0,
            1.0,
        )];
        let mut sim = sim_with(init.clone(), 0.05, 1.0, 1.0);
        let mut ref_bodies = init;
        for _ in 0..3 {
            sim.step();
            reference_step(&mut ref_bodies, 0.05, 1.0, 1.0);
        }
        assert_eq!(sim.frame, 3);
        assert_bodies_close(&sim.bodies, &ref_bodies, 1e-6, "single body");
    }

    #[test]
    fn simulation_step_boundary_counts() {
        for &n in &[2, 7, 8, 15, 16, 17, 63, 64, 65] {
            let init = utils::uniform_disc(n);
            let mut sim = sim_with(init.clone(), 0.05, 1.0, 1.0);
            let mut ref_bodies = init;
            sim.step();
            reference_step(&mut ref_bodies, 0.05, 1.0, 1.0);
            assert_bodies_close(&sim.bodies, &ref_bodies, 1e-4, &format!("n={n}"));
        }
    }

    #[test]
    fn simulation_step_colliding_and_separating_pairs() {
        let init = vec![
            Body::new(Vec2::new(0.0, 0.0), Vec2::new(2.0, 0.0), 4.0, 1.5),
            Body::new(Vec2::new(2.0, 0.0), Vec2::new(-2.0, 0.0), 2.0, 1.5),
            Body::new(Vec2::new(10.0, 0.0), Vec2::new(-1.0, 0.0), 3.0, 1.5),
            Body::new(Vec2::new(11.0, 0.0), Vec2::new(1.0, 0.0), 5.0, 1.5),
        ];
        let mut sim = sim_with(init.clone(), 0.05, 0.5, 1.0);
        let mut ref_bodies = init;
        for step in 0..4 {
            sim.step();
            reference_step(&mut ref_bodies, 0.05, 0.5, 1.0);
            assert_bodies_close(
                &sim.bodies,
                &ref_bodies,
                1e-5,
                &format!("collide step {step}"),
            );
        }
    }

    #[test]
    fn simulation_multi_step_parity_with_reference() {
        for &theta in &[0.5, 1.0] {
            let init = utils::uniform_disc(256);
            let mut sim = sim_with(init.clone(), 0.05, theta, 1.0);
            let mut ref_bodies = init;
            for step in 0..5 {
                sim.step();
                reference_step(&mut ref_bodies, 0.05, theta, 1.0);
                assert_bodies_close(
                    &sim.bodies,
                    &ref_bodies,
                    5e-4,
                    &format!("theta={theta} step={step}"),
                );
            }
            assert_eq!(sim.frame, 5);
        }
    }

    #[test]
    fn simulation_reuses_rects_scratch_buffer() {
        let mut sim = sim_with(utils::uniform_disc(128), 0.05, 1.0, 1.0);
        sim.collide();
        let cap = sim.rects.capacity();
        let ptr = sim.rects.as_ptr();
        for _ in 0..5 {
            sim.collide();
            assert_eq!(sim.rects.capacity(), cap);
            assert_eq!(sim.rects.as_ptr(), ptr);
        }
    }
}
