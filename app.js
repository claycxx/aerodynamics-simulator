'use strict';

/* ============================================================
   COMPLEX NUMBER ARITHMETIC
   ============================================================ */
const C = {
    create(re, im) { return { re, im: im ?? 0 }; },
    add(a, b) { return { re: a.re + b.re, im: a.im + b.im }; },
    sub(a, b) { return { re: a.re - b.re, im: a.im - b.im }; },
    mul(a, b) { return { re: a.re * b.re - a.im * b.im, im: a.re * b.im + a.im * b.re }; },
    div(a, b) {
        const d = b.re * b.re + b.im * b.im;
        if (d < 1e-14) return { re: 0, im: 0 };
        return { re: (a.re * b.re + a.im * b.im) / d, im: (a.im * b.re - a.re * b.im) / d };
    },
    abs(a) { return Math.sqrt(a.re * a.re + a.im * a.im); },
    arg(a) { return Math.atan2(a.im, a.re); },
    scale(a, s) { return { re: a.re * s, im: a.im * s }; },
    polar(r, theta) { return { re: r * Math.cos(theta), im: r * Math.sin(theta) }; },
    sqrt(a) {
        const r = Math.sqrt(a.re * a.re + a.im * a.im);
        if (r < 1e-14) return { re: 0, im: 0 };
        const theta = Math.atan2(a.im, a.re);
        return { re: Math.sqrt(r) * Math.cos(theta / 2), im: Math.sqrt(r) * Math.sin(theta / 2) };
    }
};

/* ============================================================
   JOUKOWSKI AIRFOIL MODEL
   ============================================================ */
class Airfoil {
    constructor() {
        this.a = 1.0;
        this.stalled = false;
        this.Cl = 0;
        this.Cd = 0;
        this.LD = 0;
        this.windAlpha = 0;
        this.pitch = 0;
        this.xOffset = 0;
        this.yOffset = 0;
        this.mach = 0;
        this.surface = [];
        this.setParams(2, 12, 5, 0, 0, 0, 50);
    }

    setParams(camberPercent, thicknessPercent, windAoADeg, pitchDeg, xOffset, yOffset, windSpeed, flapDeg = 0, altitudeM = 0, turbulencePercent = 0) {
        this.camberPercent = camberPercent;
        this.thicknessPercent = thicknessPercent;
        this.windAlpha = windAoADeg * Math.PI / 180;
        this.pitch = pitchDeg * Math.PI / 180;
        this.xOffset = xOffset;
        this.yOffset = yOffset;
        this.windSpeed = windSpeed;
        this.flapDeg = flapDeg;
        this.altitude = altitudeM;
        this.turbulence = turbulencePercent / 100;

        // ISA atmosphere — two-layer model
        // Layer 1: troposphere  0–11 000 m  (lapse rate 6.5 K/km)
        // Layer 2: tropopause  11 000–20 000 m  (isothermal at 216.65 K)
        let T, P;
        const altM = Math.min(altitudeM, 20000);
        if (altM <= 11000) {
            T = 288.15 - 0.0065 * altM;
            P = 101325 * Math.pow(T / 288.15, 5.2561);
        } else {
            T = 216.65;
            const P11 = 101325 * Math.pow(216.65 / 288.15, 5.2561);
            P = P11 * Math.exp(-0.00015769 * (altM - 11000));
        }
        this.rho = P / (287.05 * T);
        this.mu_visc = 1.458e-6 * Math.pow(T, 1.5) / (T + 110.4);  // Sutherland
        this.speedOfSound = Math.sqrt(1.4 * 287.05 * T);            // exact, not ratio approx
        this.mach = windSpeed / this.speedOfSound;

        // Ground effect
        const groundY = -2.3;
        const h = Math.max(0.1, this.yOffset - groundY);
        const hc = h / 3.0;
        this.groundEffectMultiplier = hc < 1.0 ? 1.0 + 0.15 * Math.pow(1 - hc, 2) : 1.0;
        this.groundEffectDragReduction = hc < 1.0 ? 1.0 - 0.25 * Math.pow(1 - hc, 2) : 1.0;

        // Flaps augment camber
        const effectiveCamber = camberPercent + 0.15 * flapDeg;
        this.epsilon = thicknessPercent * 0.0077;
        this.mu = effectiveCamber * 0.017;
        this.center = { re: -this.epsilon, im: this.mu };
        this.R = Math.sqrt((this.a + this.epsilon) ** 2 + this.mu ** 2);
        this.beta = Math.asin(Math.min(1, Math.max(-1, this.mu / this.R)));

        // Aerodynamic AoA: wind AoA minus physical pitch
        this.alpha = this.windAlpha - this.pitch;

        this._generateSurface();
        this._computeCoefficients();
        this.dirty = true;
    }

    _joukowski(zeta) {
        return C.add(zeta, C.div({ re: this.a * this.a, im: 0 }, zeta));
    }

    _generateSurface() {
        this.surface = [];
        const N = 180;
        for (let i = 0; i <= N; i++) {
            const theta = 2 * Math.PI * i / N;
            const zeta = C.add(this.center, C.polar(this.R, theta));
            const z = this._joukowski(zeta);
            this.surface.push({ x: z.re, y: z.im, theta });
        }
        const te = this._joukowski({ re: this.a, im: 0 });
        this.trailingEdge = { x: te.re, y: te.im };
        const leZeta = C.add(this.center, C.polar(this.R, Math.PI));
        const le = this._joukowski(leZeta);
        this.leadingEdge = { x: le.re, y: le.im };
        this.chord = this.trailingEdge.x - this.leadingEdge.x;
        this.quarterChord = {
            x: this.leadingEdge.x + this.chord * 0.25,
            y: (this.leadingEdge.y + this.trailingEdge.y) / 2
        };
    }

    // Point-in-polygon test on the precomputed Joukowski surface (local coords).
    // Used as a robust fallback alongside the Joukowski inverse-mapping check.
    _isInsidePolygon(lx, ly) {
        const pts = this.surface;
        if (!pts || pts.length < 3) return false;
        // Quick bounding-box early exit
        if (lx < this.leadingEdge.x - 0.02 || lx > this.trailingEdge.x + 0.02) return false;
        const n = pts.length - 1; // first and last point are the same
        let inside = false;
        for (let i = 0, j = n - 1; i < n; j = i++) {
            const xi = pts[i].x, yi = pts[i].y;
            const xj = pts[j].x, yj = pts[j].y;
            if ((yi > ly) !== (yj > ly) &&
                lx < (xj - xi) * (ly - yi) / (yj - yi) + xi) {
                inside = !inside;
            }
        }
        return inside;
    }

    // FIX: world → local is rotation by -pitch (inverse transform)
    _globalToLocal(gx, gy) {
        const dx = gx - this.xOffset;
        const dy = gy - this.yOffset;
        const cosP = Math.cos(this.pitch);
        const sinP = Math.sin(this.pitch);
        return {
            x: dx * cosP + dy * sinP,
            y: -dx * sinP + dy * cosP
        };
    }

    getVelocity(gx, gy, time = 0, pure = false) {
        const local = this._globalToLocal(gx, gy);
        const x = local.x;
        const y = local.y;

        const z = { re: x, im: y };
        const z2 = C.mul(z, z);
        const disc = C.sub(z2, { re: 4 * this.a * this.a, im: 0 });
        const sqrtDisc = C.sqrt(disc);
        const zeta1 = C.scale(C.add(z, sqrtDisc), 0.5);
        const zeta2 = C.scale(C.sub(z, sqrtDisc), 0.5);
        const d1 = C.abs(C.sub(zeta1, this.center));
        const d2 = C.abs(C.sub(zeta2, this.center));
        const zeta = (d1 >= d2) ? zeta1 : zeta2;

        const dist = C.abs(C.sub(zeta, this.center));
        // Primary: Joukowski inverse-mapping cylinder test
        // Secondary: polygon ray-cast on actual surface (catches edge cases near trailing edge)
        const isInside = dist < this.R * 1.005 || this._isInsidePolygon(x, y);

        const zetaMC = C.sub(zeta, this.center);
        const zetaMC2 = C.mul(zetaMC, zetaMC);
        const term1 = C.polar(1, -this.alpha);
        const term2 = C.div(C.polar(this.R * this.R, this.alpha), zetaMC2);
        const term3 = C.div({ re: 0, im: this.Gamma / (2 * Math.PI) }, zetaMC);
        const dwdzeta = C.add(C.sub(term1, term2), term3);
        const dzdzeta = C.sub({ re: 1, im: 0 }, C.div({ re: this.a * this.a, im: 0 }, C.mul(zeta, zeta)));
        const dzMag = C.abs(dzdzeta);

        if (dzMag < 0.015) {
            const windMag = Math.max(1, this.windSpeed / 50);
            return { vx: Math.cos(this.windAlpha) * windMag, vy: Math.sin(this.windAlpha) * windMag, inside: false, speed: windMag };
        }

        const vel = C.div(dwdzeta, dzdzeta);
        let lvx = vel.re;
        let lvy = -vel.im;

        // Prandtl-Glauert compressibility (perturbation correction).
        // Clamped to M=0.9 to avoid PG singularity; effect fades out above 0.9.
        if (this.mach > 0.3) {
            const mEff = Math.min(this.mach, 0.9);
            const pgBeta = Math.sqrt(1 - mEff * mEff);
            // Blend out correction above M=0.9 to avoid abrupt revert
            const blend = this.mach < 0.9 ? 1 : Math.max(0, 1 - (this.mach - 0.9) * 10);
            const vinf_x = Math.cos(this.alpha);
            const vinf_y = Math.sin(this.alpha);
            lvx = vinf_x + (lvx - vinf_x) * (1 - blend + blend / pgBeta);
            lvy = vinf_y + (lvy - vinf_y) * (1 - blend + blend / pgBeta);
        }

        // Downwash: trailing-vortex induced velocity for finite wing.
        // Only applied beyond one chord downstream to avoid double-counting
        // the bound-vortex effect already captured by the Joukowski potential flow.
        const farWakeX = this.trailingEdge.x + this.chord;
        if (x > farWakeX) {
            const AR = 6 / (1 + this.thicknessPercent / 100);
            const downwash = (2 * this.Cl) / (Math.PI * AR);
            const dwBlend = 1 - Math.exp(-(x - farWakeX) * 1.5);
            lvy -= downwash * 0.4 * Math.exp(-(x - this.trailingEdge.x) * 0.15) * dwBlend;
        }

        // Turbulence injection (skipped for clean field visualisations)
        if (!pure && this.turbulence > 0) {
            const noiseX = (Math.sin(x * 15 + time * 40) * Math.cos(y * 10 - time * 30)) * this.turbulence * 0.4;
            const noiseY = (Math.cos(x * 12 - time * 35) * Math.sin(y * 13 + time * 45)) * this.turbulence * 0.4;
            lvx += noiseX;
            lvy += noiseY;
        }

        // Stall wake vortex shedding (skipped for clean field visualisations)
        if (!pure && this.stalled) {
            const cosA = Math.cos(this.alpha);
            const sinA = Math.sin(this.alpha);
            const xWind = x * cosA + y * sinA;
            const yWind = -x * sinA + y * cosA;
            const sepWind = this.separationPoint * cosA;
            const teWind = this.trailingEdge.x * cosA;

            const wakeWidth = 0.5 + Math.max(0, xWind - sepWind) * 0.4 * Math.sin(Math.abs(this.alpha));
            
            const edgeDist = wakeWidth - Math.abs(yWind);
            const yBlend = 0.5 + 0.5 * Math.tanh(edgeDist * 6);
            const xBlend = 0.5 + 0.5 * Math.tanh((xWind - sepWind) * 6);
            const totalBlend = xBlend * yBlend;

            if (totalBlend > 0.01) {
                const strouhal = 0.2;
                const freq = strouhal * this.windSpeed / this.chord;
                const k = 2 * Math.PI / (this.chord * 1.5);
                const omega = 2 * Math.PI * freq;
                const phase = k * (xWind - teWind) - omega * time;
                const intensity = 0.5 * Math.exp(-Math.max(0, xWind - teWind) * 0.2) * totalBlend;
                const lvx_wind = -intensity * Math.sin(phase) * Math.sign(yWind);
                const lvy_wind = intensity * Math.cos(phase);
                lvx += lvx_wind * cosA - lvy_wind * sinA;
                lvy += lvx_wind * sinA + lvy_wind * cosA;
            }
        }

        // FIX: rotate local velocity back to global — use +pitch (inverse of _globalToLocal's -pitch)
        const cosP = Math.cos(this.pitch);
        const sinP = Math.sin(this.pitch);
        const gvx = lvx * cosP - lvy * sinP;
        const gvy = lvx * sinP + lvy * cosP;

        const speed = Math.sqrt(gvx * gvx + gvy * gvy);
        return { vx: gvx, vy: gvy, inside: isInside, speed };
    }

    _computeCoefficients() {
        const tc = this.thicknessPercent / 100;
        const cam = this.camberPercent / 100;

        const stallAngle = (12 + 40 * tc - 10 * cam) * Math.PI / 180;
        const alpha = this.alpha;

        // Cl slope with thickness correction
        const slopeCorrection = 1.0 / (1.0 + 2.0 * tc);
        const Cl_potential = 2 * Math.PI * Math.sin(alpha + this.beta) * slopeCorrection;
        const Cl_flat = 2 * Math.sin(alpha) * Math.cos(alpha);

        const alphaAbs = Math.abs(alpha);
        const stallBlend = 0.5 + 0.5 * Math.tanh((alphaAbs - stallAngle) * 8);

        // Prandtl-Glauert — clamped to M=0.9, blended out above to avoid singularity
        let pg = 1;
        if (this.mach > 0.3) {
            const mEff = Math.min(this.mach, 0.9);
            const pgRaw = 1 / Math.sqrt(1 - mEff * mEff);
            const blend = this.mach < 0.9 ? 1 : Math.max(0, 1 - (this.mach - 0.9) * 10);
            pg = 1 + (pgRaw - 1) * blend;
        }

        const baseCl = (Cl_potential * (1 - stallBlend) + Cl_flat * stallBlend) * pg;
        this.Cl = baseCl * this.groundEffectMultiplier;
        this.stalled = alphaAbs > stallAngle * 0.8;

        if (this.stalled) {
            const excess = Math.max(0, alphaAbs - stallAngle * 0.7);
            const sepFrac = Math.max(0.1, 1.0 - excess * 3.0);
            this.separationPoint = this.leadingEdge.x + this.chord * sepFrac;
        } else {
            this.separationPoint = this.trailingEdge.x;
        }

        const Re = Math.max(1e4, (this.rho * this.windSpeed * this.chord) / this.mu_visc);
        this.reValue = Re;

        const Cd_friction = 0.074 / Math.pow(Re, 0.2);
        const AR = 6 / (1 + tc);
        const Cd_induced = (this.Cl * this.Cl / (Math.PI * AR * 0.85)) * this.groundEffectDragReduction;
        const Cd_pressure = this.stalled ? 0.15 * Math.sin(alphaAbs) : 0.002;

        this.Cd = Cd_friction + Cd_induced + Cd_pressure;
        if (this.mach > 0.8) {
            this.Cd += 0.05 * Math.pow((this.mach - 0.8) * 5, 2);
        }

        // Thin-airfoil theory: Cm_c/4 = -π/4 * (camber/chord)
        const effectiveCamber = this.camberPercent + 0.15 * this.flapDeg;
        this.Cm = -Math.PI / 4 * (effectiveCamber / 100) * Math.cos(this.alpha) - 0.005 * this.flapDeg;
        this.LD = this.Cd > 0.001 ? Math.abs(this.Cl) / this.Cd : 0;

        // Realistic stall circulation: Scale Gamma by the stalled lift coefficient ratio
        const potentialGamma = 4 * Math.PI * this.R * Math.sin(this.alpha + this.beta);
        const baseClUnscaled = Cl_potential * (1 - stallBlend) + Cl_flat * stallBlend;
        if (Math.abs(Cl_potential) > 0.001) {
            this.Gamma = potentialGamma * (baseClUnscaled / Cl_potential);
        } else {
            this.Gamma = potentialGamma;
        }
    }

    getSurfacePressure() {
        const data = [];
        let minVelIndex = 0, minVel = 999;

        for (let i = 0; i < this.surface.length; i++) {
            const theta = this.surface[i].theta;
            let Vtheta = -2 * Math.sin(theta - this.alpha) + this.Gamma / (2 * Math.PI * this.R);
            const zeta = C.add(this.center, C.polar(this.R, theta));
            const dzdzeta = C.sub({ re: 1, im: 0 }, C.div({ re: this.a * this.a, im: 0 }, C.mul(zeta, zeta)));
            const dzMag = Math.max(C.abs(dzdzeta), 0.02);
            let Vsurf = Math.abs(Vtheta) / dzMag;

            if (this.mach > 0.3 && this.mach < 0.95) {
                const pgBeta = Math.sqrt(1 - this.mach * this.mach);
                Vsurf = 1 + (Vsurf - 1) / pgBeta;
            }

            const dx = this.surface[i].x;
            const dy = this.surface[i].y;
            const cosA = Math.cos(this.alpha);
            const sinA = Math.sin(this.alpha);
            const xWind = dx * cosA + dy * sinA;
            const yWind = -dx * sinA + dy * cosA;
            const isSuctionSide = yWind * this.alpha > 0;
            const sepWind = this.separationPoint * cosA;

            if (this.stalled && isSuctionSide && xWind > sepWind) {
                Vsurf = 0.5;
            }

            if (Vsurf < minVel) { minVel = Vsurf; minVelIndex = i; }

            let Cp = 1 - Vsurf * Vsurf;

            // FIX: correct rotation sign for surface point → global
            const cosP = Math.cos(this.pitch);
            const sinP = Math.sin(this.pitch);
            const isUpper = theta > 0 && theta < Math.PI;

            data.push({
                x:  dx * cosP - dy * sinP + this.xOffset,
                y:  dx * sinP + dy * cosP + this.yOffset,
                localX: dx,
                isUpper,
                Cp: Math.max(-6, Math.min(1, Cp))
            });
        }

        this.stagnationPointLocal = {
            x: this.surface[minVelIndex].x,
            y: this.surface[minVelIndex].y
        };

        // Shock points (Mach > 0.3)
        this.shockPointsLocal = [];
        if (this.mach > 0.3) {
            let maxVelUpper = -1, maxVelLower = -1;
            let maxIdxUpper = -1, maxIdxLower = -1;
            for (let i = 0; i < this.surface.length; i++) {
                const theta = this.surface[i].theta;
                const isUpper = theta > 0 && theta < Math.PI;
                let Vtheta = -2 * Math.sin(theta - this.alpha) + this.Gamma / (2 * Math.PI * this.R);
                const zeta = C.add(this.center, C.polar(this.R, theta));
                const dzMag = Math.max(C.abs(C.sub({ re: 1, im: 0 }, C.div({ re: this.a * this.a, im: 0 }, C.mul(zeta, zeta)))), 0.02);
                let Vsurf = Math.abs(Vtheta) / dzMag;
                if (isUpper && Vsurf > maxVelUpper) { maxVelUpper = Vsurf; maxIdxUpper = i; }
                if (!isUpper && Vsurf > maxVelLower) { maxVelLower = Vsurf; maxIdxLower = i; }
            }
            if (maxIdxUpper !== -1 && maxVelUpper > 1.2) this.shockPointsLocal.push({ x: this.surface[maxIdxUpper].x, y: this.surface[maxIdxUpper].y, isUpper: true });
            if (maxIdxLower !== -1 && maxVelLower > 1.2) this.shockPointsLocal.push({ x: this.surface[maxIdxLower].x, y: this.surface[maxIdxLower].y, isUpper: false });
        }

        return data;
    }
}

/* ============================================================
   PARTICLE SYSTEM
   ============================================================ */
class ParticleSystem {
    constructor(count, bounds) {
        this.count = count;
        this.bounds = bounds;
        this.trailLength = 8;
        this.particles = [];
        this._init();
    }

    _init() {
        for (let i = 0; i < this.count; i++) {
            this.particles.push(this._spawn(true));
        }
    }

    _spawn(randomX, airfoil) {
        const b = this.bounds;
        if (randomX) {
            return {
                x: b.xMin + Math.random() * (b.xMax - b.xMin),
                y: b.yMin + Math.random() * (b.yMax - b.yMin),
                trail: [], speed: 0, age: 0,
                maxAge: 180 + Math.random() * 320
            };
        }

        const windAlpha = airfoil ? airfoil.windAlpha : 0;
        const vx = Math.cos(windAlpha);
        const vy = Math.sin(windAlpha);
        const w = b.xMax - b.xMin;
        const h = b.yMax - b.yMin;
        const fluxX = Math.abs(vx) * h;
        const fluxY = Math.abs(vy) * w;
        const totalFlux = fluxX + fluxY;

        let px, py;
        if (totalFlux > 1e-5 && Math.random() * totalFlux < fluxX) {
            px = (vx > 0) ? b.xMin - Math.random() * 0.3 : b.xMax + Math.random() * 0.3;
            py = b.yMin + Math.random() * h;
        } else {
            px = b.xMin + Math.random() * w;
            py = (vy > 0) ? b.yMin - Math.random() * 0.3 : b.yMax + Math.random() * 0.3;
        }

        return { x: px, y: py, trail: [], speed: 0, age: 0, maxAge: 180 + Math.random() * 320 };
    }

    update(airfoil, dt, time) {
        const b = this.bounds;
        for (let i = 0; i < this.count; i++) {
            const p = this.particles[i];
            const vel = airfoil.getVelocity(p.x, p.y, time);

            if (vel.inside) {
                this.particles[i] = this._spawn(false, airfoil);
                continue;
            }

            p.trail.push({ x: p.x, y: p.y, speed: vel.speed });
            if (p.trail.length > this.trailLength) p.trail.shift();

            const hx = p.x + vel.vx * dt * 0.5;
            const hy = p.y + vel.vy * dt * 0.5;
            const hv = airfoil.getVelocity(hx, hy, time);

            if (!hv.inside) {
                p.x += hv.vx * dt;
                p.y += hv.vy * dt;
            } else {
                p.x += vel.vx * dt;
                p.y += vel.vy * dt;
            }

            p.speed = vel.speed;
            p.age++;

            const margin = 1.0;
            if (p.x > b.xMax + margin || p.x < b.xMin - margin ||
                p.y > b.yMax + margin || p.y < b.yMin - margin ||
                p.age > p.maxAge) {
                this.particles[i] = this._spawn(false, airfoil);
            }
        }
    }
}

/* ============================================================
   RENDERER
   ============================================================ */
class Renderer {
    constructor(canvas) {
        this.canvas = canvas;
        this.ctx = canvas.getContext('2d', { alpha: false });

        this.pCanvas = document.createElement('canvas');
        this.pCtx = this.pCanvas.getContext('2d');

        this.resize();
    }

    resize() {
        const dpr = window.devicePixelRatio || 1;
        const rect = this.canvas.parentElement.getBoundingClientRect();
        this.canvas.width = rect.width * dpr;
        this.canvas.height = rect.height * dpr;
        this.canvas.style.width = rect.width + 'px';
        this.canvas.style.height = rect.height + 'px';
        this.ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
        this.w = rect.width;
        this.h = rect.height;
        this.scale = this.w / 8;
        this.ox = this.w * 0.35;
        this.oy = this.h * 0.5;

        // pScale=6 for significantly better perf (FPS) across the board
        this.pScale = 6;
        this.pCanvas.width = Math.ceil(this.w / this.pScale);
        this.pCanvas.height = Math.ceil(this.h / this.pScale);
        this.pData = this.pCtx.createImageData(this.pCanvas.width, this.pCanvas.height);
    }

    toCanvas(x, y) { return { x: this.ox + x * this.scale, y: this.oy - y * this.scale }; }
    toPhysical(cx, cy) { return { x: (cx - this.ox) / this.scale, y: -(cy - this.oy) / this.scale }; }

    clear() {
        const ctx = this.ctx;
        const g = ctx.createLinearGradient(0, 0, 0, this.h);
        g.addColorStop(0, '#070b16');
        g.addColorStop(0.5, '#0a0f1e');
        g.addColorStop(1, '#080d1a');
        ctx.fillStyle = g;
        ctx.fillRect(0, 0, this.w, this.h);
    }

    drawGrid() {
        const ctx = this.ctx;
        const tl = this.toPhysical(0, 0);
        const br = this.toPhysical(this.w, this.h);
        const step = 0.5;
        ctx.strokeStyle = 'rgba(100, 140, 255, 0.05)';
        ctx.lineWidth = 0.5;
        ctx.beginPath();
        const xs = Math.floor(tl.x / step) * step;
        const xe = Math.ceil(br.x / step) * step;
        const ys = Math.floor(br.y / step) * step;
        const ye = Math.ceil(tl.y / step) * step;
        for (let x = xs; x <= xe; x += step) {
            const p = this.toCanvas(x, 0);
            ctx.moveTo(p.x, 0); ctx.lineTo(p.x, this.h);
        }
        for (let y = ys; y <= ye; y += step) {
            const p = this.toCanvas(0, y);
            ctx.moveTo(0, p.y); ctx.lineTo(this.w, p.y);
        }
        ctx.stroke();
    }

    // PRESSURE colormap: deep-blue → blue → cyan → green → yellow → red → dark-red
    // Classic CFD "jet" style. Input Cp range: [-4, 1]; returns [r,g,b]
    _cpToRGB(Cp) {
        const t = (Math.max(-4, Math.min(1, Cp)) + 4) / 5; // 0=low pressure, 1=high pressure
        let r, g, b;
        if (t < 0.125) {
            // deep navy → blue
            const f = t / 0.125;
            r = 0; g = 0; b = Math.round(128 + f * 127);
        } else if (t < 0.375) {
            // blue → cyan
            const f = (t - 0.125) / 0.25;
            r = 0; g = Math.round(f * 255); b = 255;
        } else if (t < 0.625) {
            // cyan → yellow
            const f = (t - 0.375) / 0.25;
            r = Math.round(f * 255); g = 255; b = Math.round(255 * (1 - f));
        } else if (t < 0.875) {
            // yellow → red
            const f = (t - 0.625) / 0.25;
            r = 255; g = Math.round(255 * (1 - f)); b = 0;
        } else {
            // red → dark-red
            const f = (t - 0.875) / 0.125;
            r = Math.round(255 * (1 - f * 0.45)); g = 0; b = 0;
        }
        return [r, g, b];
    }

    // IMPROVED PRESSURE FIELD
    // - Inside airfoil renders solid black (no bleed-through)
    // - Uses 'source-over' with per-pixel alpha instead of 'screen' to avoid ghosting
    // - Thin dark iso-contour lines drawn via alpha dip at band boundaries
    drawPressureFieldSmooth(airfoil, time) {
        const pd = this.pData.data;
        const w = this.pCanvas.width;
        const h = this.pCanvas.height;
        const pScale = this.pScale;

        for (let py = 0; py < h; py++) {
            for (let px = 0; px < w; px++) {
                const phys = this.toPhysical(px * pScale, py * pScale);
                const vel = airfoil.getVelocity(phys.x, phys.y, time, true);
                const idx = (py * w + px) * 4;

                if (vel.inside) {
                    // Airfoil interior — solid dark grey
                    pd[idx] = 18; pd[idx+1] = 22; pd[idx+2] = 30; pd[idx+3] = 255;
                    continue;
                }

                const Cp = Math.max(-4, Math.min(1, 1 - vel.speed * vel.speed));
                const rgb = this._cpToRGB(Cp);
                pd[idx]   = rgb[0];
                pd[idx+1] = rgb[1];
                pd[idx+2] = rgb[2];
                pd[idx+3] = 255;
            }
        }

        this.pCtx.putImageData(this.pData, 0, 0);
        this.ctx.save();
        this.ctx.globalCompositeOperation = 'source-over';
        this.ctx.imageSmoothingEnabled = true;
        this.ctx.imageSmoothingQuality = 'high';
        this.ctx.drawImage(this.pCanvas, 0, 0, this.w, this.h);
        this.ctx.restore();
    }

    // IMPROVED VORTICITY FIELD
    // - Central finite differences (was already fixed, keeping)
    // - Clean diverging colormap: negative curl = deep blue, positive = deep red, zero = dark background
    // - Minimum alpha so freestream fills canvas with dark tint instead of showing background
    // - Gamma correction for better mid-range visibility
    drawVorticityFieldSmooth(airfoil, time) {
        const pd = this.pData.data;
        const w = this.pCanvas.width;
        const h = this.pCanvas.height;
        const pScale = this.pScale;
        
        // Cache arrays for the velocity field to reduce getVelocity calls from 5 per pixel to 1
        if (!this._vorticityVx || this._vorticityVx.length !== w * h) {
            this._vorticityVx = new Float32Array(w * h);
            this._vorticityVy = new Float32Array(w * h);
            this._vorticityInside = new Uint8Array(w * h);
        }
        
        const vx = this._vorticityVx;
        const vy = this._vorticityVy;
        const inside = this._vorticityInside;

        // Pass 1: Compute velocity field
        for (let py = 0; py < h; py++) {
            for (let px = 0; px < w; px++) {
                const phys = this.toPhysical(px * pScale, py * pScale);
                const vel = airfoil.getVelocity(phys.x, phys.y, 0, true);
                const idx = py * w + px;
                inside[idx] = vel.inside ? 1 : 0;
                vx[idx] = vel.vx;
                vy[idx] = vel.vy;
            }
        }

        const epsPhys = pScale / this.scale;

        // Pass 2: Compute curl + map to colour
        for (let py = 0; py < h; py++) {
            for (let px = 0; px < w; px++) {
                const idx = py * w + px;
                const pdIdx = idx * 4;

                // Airfoil interior: solid very-dark background
                if (inside[idx]) {
                    pd[pdIdx] = 12; pd[pdIdx+1] = 15; pd[pdIdx+2] = 22; pd[pdIdx+3] = 255;
                    continue;
                }

                const pxP = Math.min(w - 1, px + 1);
                const pxM = Math.max(0, px - 1);
                const pyP = Math.min(h - 1, py + 1);
                const pyM = Math.max(0, py - 1);

                const dxPhys = (pxP - pxM) * epsPhys;
                const dvydx = dxPhys > 0 ? (vy[py * w + pxP] - vy[py * w + pxM]) / dxPhys : 0;

                const dyPhys = -(pyP - pyM) * epsPhys;
                const dvxdy = dyPhys < 0 ? (vx[pyP * w + px] - vx[pyM * w + px]) / dyPhys : 0;

                const curl = dvydx - dvxdy;
                const absCurl = Math.abs(curl);

                // Perceptually-uniform gamma: √ compression boosts visibility of weak vorticity
                const t = Math.pow(Math.min(1, absCurl / 5.0), 0.45);

                // Plasma-inspired diverging colormap.
                // Positive (CCW / suction side): black → violet → hot magenta → bright yellow
                // Negative (CW / pressure side): black → deep indigo → electric cyan → white-cyan
                let r, g, b;
                if (curl >= 0) {
                    // 3-stop: black(0) → magenta(0.5) → yellow(1)
                    if (t < 0.5) {
                        const f = t * 2;
                        r = Math.round(180 * f);
                        g = Math.round(0);
                        b = Math.round(220 * f);
                    } else {
                        const f = (t - 0.5) * 2;
                        r = Math.round(180 + 75 * f);
                        g = Math.round(80 + 175 * f);
                        b = Math.round(220 * (1 - f));
                    }
                } else {
                    // 3-stop: black(0) → electric blue(0.5) → bright cyan(1)
                    if (t < 0.5) {
                        const f = t * 2;
                        r = Math.round(0);
                        g = Math.round(40 * f);
                        b = Math.round(255 * f);
                    } else {
                        const f = (t - 0.5) * 2;
                        r = Math.round(0);
                        g = Math.round(40 + 215 * f);
                        b = Math.round(255);
                    }
                }

                // Alpha: black at zero curl → opaque at full curl (natural bloom targets)
                const a = Math.round(255 * Math.pow(t, 0.45));

                pd[pdIdx]   = r;
                pd[pdIdx+1] = g;
                pd[pdIdx+2] = b;
                pd[pdIdx+3] = a;
            }
        }

        this.pCtx.putImageData(this.pData, 0, 0);
        this.ctx.save();
        this.ctx.imageSmoothingEnabled = true;
        this.ctx.imageSmoothingQuality = 'high';

        // Bloom pass — draw blurred vorticity on top with screen blending
        // This creates a natural glow around high-curl regions without extra render targets
        this.ctx.globalCompositeOperation = 'screen';
        this.ctx.filter = 'blur(10px)';
        this.ctx.drawImage(this.pCanvas, 0, 0, this.w, this.h);
        this.ctx.filter = 'blur(3px)';
        this.ctx.drawImage(this.pCanvas, 0, 0, this.w, this.h);

        // Sharp crisp layer on top
        this.ctx.globalCompositeOperation = 'source-over';
        this.ctx.filter = 'none';
        this.ctx.drawImage(this.pCanvas, 0, 0, this.w, this.h);
        this.ctx.restore();
    }

    drawAirfoil(airfoil, showPressure, cpData, time = 0) {
        const ctx = this.ctx;

        if (showPressure && cpData) {
            ctx.lineWidth = 4;
            for (let i = 0; i < cpData.length - 1; i++) {
                const p1 = this.toCanvas(cpData[i].x, cpData[i].y);
                const p2 = this.toCanvas(cpData[i + 1].x, cpData[i + 1].y);
                ctx.beginPath();
                ctx.moveTo(p1.x, p1.y);
                ctx.lineTo(p2.x, p2.y);
                const rgb = this._cpToRGB(cpData[i].Cp);
                ctx.strokeStyle = `rgb(${rgb[0]},${rgb[1]},${rgb[2]})`;
                ctx.stroke();
            }
        }

        ctx.beginPath();
        for (let i = 0; i < cpData.length; i++) {
            const p = this.toCanvas(cpData[i].x, cpData[i].y);
            i === 0 ? ctx.moveTo(p.x, p.y) : ctx.lineTo(p.x, p.y);
        }
        ctx.closePath();

        let sumCpUpper = 0, countUpper = 0;
        let sumCpLower = 0, countLower = 0;
        for (const p of cpData) {
            if (p.isUpper) { sumCpUpper += p.Cp; countUpper++; }
            else { sumCpLower += p.Cp; countLower++; }
        }
        const avgCpUpper = countUpper > 0 ? sumCpUpper / countUpper : 0;
        const avgCpLower = countLower > 0 ? sumCpLower / countLower : 0;

        const upperColor = this._cpToRGB(avgCpUpper);
        const lowerColor = this._cpToRGB(avgCpLower);

        // FIX: gradient uses pitch-correct global positions
        const cosP = Math.cos(airfoil.pitch);
        const sinP = Math.sin(airfoil.pitch);
        const leGx = airfoil.leadingEdge.x * cosP - airfoil.leadingEdge.y * sinP + airfoil.xOffset;
        const leGy = airfoil.leadingEdge.x * sinP + airfoil.leadingEdge.y * cosP + airfoil.yOffset;
        const le = this.toCanvas(leGx, leGy);
        const gf = ctx.createLinearGradient(le.x, le.y - 35, le.x, le.y + 35);
        gf.addColorStop(0, `rgba(${upperColor[0]},${upperColor[1]},${upperColor[2]},1.0)`);
        gf.addColorStop(1, `rgba(${lowerColor[0]},${lowerColor[1]},${lowerColor[2]},1.0)`);

        ctx.fillStyle = gf;
        ctx.fill();

        ctx.strokeStyle = '#00e5ff';
        ctx.lineWidth = 2.0;
        ctx.shadowColor = '#00e5ff';
        ctx.shadowBlur = 8;
        ctx.stroke();
        ctx.shadowBlur = 0;

        // Boundary layer thickness halo
        ctx.save();
        ctx.strokeStyle = 'rgba(0, 230, 118, 0.4)';
        ctx.lineWidth = 1.2;
        ctx.setLineDash([2, 4]);
        ctx.beginPath();
        const N = cpData.length;
        for (let i = 0; i < N; i++) {
            const p = cpData[i];
            const prev = cpData[(i - 1 + N) % N];
            const next = cpData[(i + 1) % N];
            const tx = next.x - prev.x;
            const ty = next.y - prev.y;
            const tLen = Math.sqrt(tx*tx + ty*ty);
            if (tLen < 1e-4) continue;
            const nx = -ty / tLen;
            const ny = tx / tLen;
            const sX = p.localX - airfoil.leadingEdge.x;
            if (sX < 0) continue;
            const Rex = Math.max(10, (airfoil.rho * airfoil.windSpeed * sX) / airfoil.mu_visc);
            const delta = 5.0 * sX / Math.sqrt(Rex);
            const ox = p.x + nx * delta * 0.12;
            const oy = p.y + ny * delta * 0.12;
            const pt = this.toCanvas(ox, oy);
            if (i === 0) ctx.moveTo(pt.x, pt.y);
            else ctx.lineTo(pt.x, pt.y);
        }
        ctx.closePath();
        ctx.stroke();
        ctx.setLineDash([]);
        ctx.restore();

        // Shock wave lines
        if (airfoil.mach > 0.3 && airfoil.shockPointsLocal && airfoil.shockPointsLocal.length > 0) {
            ctx.save();
            const shimmer = 0.75 + 0.25 * Math.sin(time * 75);
            for (const sp of airfoil.shockPointsLocal) {
                const cpL = Math.cos(airfoil.pitch);
                const spL = Math.sin(airfoil.pitch);
                const gx = sp.x * cpL - sp.y * spL + airfoil.xOffset;
                const gy = sp.x * spL + sp.y * cpL + airfoil.yOffset;
                const pt = this.toCanvas(gx, gy);
                const shockAngle = Math.PI/2 - Math.asin(1/Math.max(1.1, airfoil.mach));
                const sign = sp.isUpper ? 1 : -1;
                const strength = Math.min(1, (airfoil.mach - 0.3) * 1.5);
                ctx.strokeStyle = `rgba(255, 255, 255, ${strength * shimmer})`;
                ctx.lineWidth = 3.5;
                ctx.shadowColor = '#00e5ff';
                ctx.shadowBlur = 8;
                ctx.beginPath();
                ctx.moveTo(pt.x, pt.y);
                ctx.lineTo(pt.x + 80 * Math.cos(-shockAngle * sign - airfoil.pitch),
                           pt.y - 80 * Math.sin(-shockAngle * sign - airfoil.pitch));
                ctx.stroke();
                ctx.shadowBlur = 0;
                ctx.lineWidth = 1.0;
                ctx.strokeStyle = `rgba(0, 229, 255, ${strength * shimmer * 0.35})`;
                for (let k = 1; k <= 3; k++) {
                    ctx.beginPath();
                    ctx.moveTo(pt.x, pt.y);
                    const fanAng = -shockAngle * sign - airfoil.pitch - k * 0.08 * sign;
                    ctx.lineTo(pt.x + 75 * Math.cos(fanAng), pt.y - 75 * Math.sin(fanAng));
                    ctx.stroke();
                }
            }
            ctx.restore();
        }

        // Cm arc
        if (Math.abs(airfoil.Cm) > 0.001) {
            const cpL = Math.cos(airfoil.pitch);
            const spL = Math.sin(airfoil.pitch);
            const qcGlobal = {
                x: airfoil.quarterChord.x * cpL - airfoil.quarterChord.y * spL + airfoil.xOffset,
                y: airfoil.quarterChord.x * spL + airfoil.quarterChord.y * cpL + airfoil.yOffset
            };
            const qc = this.toCanvas(qcGlobal.x, qcGlobal.y);
            ctx.save();
            ctx.strokeStyle = '#e91e63';
            ctx.lineWidth = 2.2;
            ctx.beginPath();
            const radius = 28;
            const startAng = -Math.PI / 3;
            const endAng = Math.PI / 3;
            ctx.arc(qc.x, qc.y, radius, startAng, endAng);
            ctx.stroke();
            const arrowAng = airfoil.Cm < 0 ? endAng : startAng;
            const arrowDir = airfoil.Cm < 0 ? arrowAng + Math.PI/2 : arrowAng - Math.PI/2;
            const ax = qc.x + radius * Math.cos(arrowAng);
            const ay = qc.y + radius * Math.sin(arrowAng);
            ctx.beginPath();
            ctx.moveTo(ax, ay);
            ctx.lineTo(ax - 7 * Math.cos(arrowDir - 0.5), ay - 7 * Math.sin(arrowDir - 0.5));
            ctx.moveTo(ax, ay);
            ctx.lineTo(ax - 7 * Math.cos(arrowDir + 0.5), ay - 7 * Math.sin(arrowDir + 0.5));
            ctx.stroke();
            ctx.font = '600 10px Inter, sans-serif';
            ctx.fillStyle = '#e91e63';
            ctx.fillText('Cm', ax + 6, ay);
            ctx.restore();
        }
    }

    _velocityColorStr(speed, maxSpeed, alpha = 1) {
        const t = Math.min(speed / maxSpeed, 1);
        if (t < 0.2) {
            const f = t / 0.2;
            return `rgba(${Math.round(20*f)},${Math.round(80+50*f)},${Math.round(180+75*f)},${alpha})`;
        } else if (t < 0.4) {
            const f = (t - 0.2) / 0.2;
            return `rgba(${Math.round(20*(1-f))},${Math.round(130+100*f)},${Math.round(255*(1-f*0.3))},${alpha})`;
        } else if (t < 0.6) {
            const f = (t - 0.4) / 0.2;
            return `rgba(${Math.round(30*f)},${Math.round(230+25*f)},${Math.round(178*(1-f))},${alpha})`;
        } else if (t < 0.8) {
            const f = (t - 0.6) / 0.2;
            return `rgba(${Math.round(30+225*f)},255,0,${alpha})`;
        } else {
            const f = (t - 0.8) / 0.2;
            return `rgba(255,${Math.round(255*(1-f*0.8))},0,${alpha})`;
        }
    }

    drawParticles(particleSystem) {
        const ctx = this.ctx;
        const maxSpeed = 2.8;
        ctx.lineWidth = 2.0;
        ctx.globalCompositeOperation = 'screen';

        for (const p of particleSystem.particles) {
            const trail = p.trail;
            if (trail.length < 2) continue;
            for (let i = 1; i < trail.length; i++) {
                ctx.beginPath();
                const pt1 = this.toCanvas(trail[i - 1].x, trail[i - 1].y);
                const pt2 = this.toCanvas(trail[i].x, trail[i].y);
                ctx.moveTo(pt1.x, pt1.y);
                ctx.lineTo(pt2.x, pt2.y);
                const alpha = (i / trail.length) * 0.7;
                ctx.strokeStyle = this._velocityColorStr(trail[i].speed || p.speed, maxSpeed, alpha);
                ctx.stroke();
            }
            const head = this.toCanvas(p.x, p.y);
            ctx.beginPath();
            ctx.arc(head.x, head.y, 2.5, 0, Math.PI * 2);
            ctx.fillStyle = this._velocityColorStr(p.speed, maxSpeed, 1.0);
            ctx.fill();
        }
        ctx.globalCompositeOperation = 'source-over';
    }

    drawForceVectors(airfoil) {
        const ctx = this.ctx;
        const cosP = Math.cos(airfoil.pitch);
        const sinP = Math.sin(airfoil.pitch);
        const qcGlobal = {
            x: airfoil.quarterChord.x * cosP - airfoil.quarterChord.y * sinP + airfoil.xOffset,
            y: airfoil.quarterChord.x * sinP + airfoil.quarterChord.y * cosP + airfoil.yOffset
        };
        const qc = this.toCanvas(qcGlobal.x, qcGlobal.y);
        const forceScale = 0.8;

        const lDir = airfoil.windAlpha + Math.PI / 2;
        const lMag = Math.abs(airfoil.Cl) * forceScale;
        const lSign = airfoil.Cl >= 0 ? 1 : -1;
        const lEndGlobal = {
            x: qcGlobal.x + lSign * Math.cos(lDir) * lMag,
            y: qcGlobal.y + lSign * Math.sin(lDir) * lMag
        };
        const lx = this.toCanvas(lEndGlobal.x, lEndGlobal.y);
        this._drawArrow(ctx, qc.x, qc.y, lx.x, lx.y, '#00e676', 'Lift');

        const dMag = airfoil.Cd * forceScale * 10;
        const dEndGlobal = {
            x: qcGlobal.x + Math.cos(airfoil.windAlpha) * dMag,
            y: qcGlobal.y + Math.sin(airfoil.windAlpha) * dMag
        };
        const dx = this.toCanvas(dEndGlobal.x, dEndGlobal.y);
        this._drawArrow(ctx, qc.x, qc.y, dx.x, dx.y, '#ffab00', 'Drag');
    }

    _drawArrow(ctx, x1, y1, x2, y2, color, label) {
        const dx = x2 - x1, dy = y2 - y1;
        const len = Math.sqrt(dx * dx + dy * dy);
        if (len < 4) return;
        const ang = Math.atan2(dy, dx);
        const hl = Math.min(14, len * 0.3);
        ctx.beginPath();
        ctx.moveTo(x1, y1); ctx.lineTo(x2, y2);
        ctx.strokeStyle = color; ctx.lineWidth = 2.5; ctx.stroke();
        ctx.beginPath();
        ctx.moveTo(x2, y2);
        ctx.lineTo(x2 - hl * Math.cos(ang - 0.4), y2 - hl * Math.sin(ang - 0.4));
        ctx.moveTo(x2, y2);
        ctx.lineTo(x2 - hl * Math.cos(ang + 0.4), y2 - hl * Math.sin(ang + 0.4));
        ctx.stroke();
        if (label) {
            ctx.font = '600 11px Inter, sans-serif';
            ctx.fillStyle = color;
            ctx.fillText(label, x2 + 8, y2 - 8);
        }
    }

    drawInfoOverlay(airfoil) {
        const ctx = this.ctx;
        if (!airfoil.stagnationPointLocal) return;
        const sp = airfoil.stagnationPointLocal;
        const cosP = Math.cos(airfoil.pitch);
        const sinP = Math.sin(airfoil.pitch);
        const gx = sp.x * cosP - sp.y * sinP + airfoil.xOffset;
        const gy = sp.x * sinP + sp.y * cosP + airfoil.yOffset;
        const pt = this.toCanvas(gx, gy);
        ctx.beginPath();
        ctx.arc(pt.x, pt.y, 4.5, 0, Math.PI * 2);
        ctx.fillStyle = '#ff007f';
        ctx.fill();
        ctx.strokeStyle = '#fff';
        ctx.lineWidth = 1.5;
        ctx.stroke();
    }

    drawWindIndicator(airfoil) {
        const ctx = this.ctx;
        const x = 65, y = 65;
        const radius = 35;
        const ang = -airfoil.windAlpha;

        ctx.save();
        ctx.translate(x, y);
        ctx.strokeStyle = 'rgba(100, 140, 255, 0.18)';
        ctx.lineWidth = 1.5;
        ctx.beginPath();
        ctx.arc(0, 0, radius, 0, Math.PI * 2);
        ctx.stroke();
        ctx.strokeStyle = 'rgba(100, 140, 255, 0.3)';
        ctx.lineWidth = 1;
        for (let i = 0; i < 4; i++) {
            ctx.beginPath();
            ctx.moveTo((radius - 4) * Math.cos(i * Math.PI/2), (radius - 4) * Math.sin(i * Math.PI/2));
            ctx.lineTo(radius * Math.cos(i * Math.PI/2), radius * Math.sin(i * Math.PI/2));
            ctx.stroke();
        }
        ctx.save();
        ctx.rotate(-airfoil.pitch);
        ctx.beginPath();
        ctx.moveTo(-16, 0);
        ctx.bezierCurveTo(-8, -6, 8, -4, 16, 0);
        ctx.bezierCurveTo(8, 2.5, -8, 3, -16, 0);
        ctx.fillStyle = 'rgba(0, 229, 255, 0.15)';
        ctx.fill();
        ctx.strokeStyle = 'rgba(0, 229, 255, 0.4)';
        ctx.lineWidth = 1.0;
        ctx.stroke();
        ctx.restore();
        ctx.beginPath();
        ctx.moveTo(-radius * Math.cos(ang), -radius * Math.sin(ang));
        ctx.lineTo(radius * Math.cos(ang), radius * Math.sin(ang));
        ctx.strokeStyle = '#00e5ff';
        ctx.lineWidth = 1.8;
        ctx.stroke();
        ctx.beginPath();
        ctx.moveTo(radius * Math.cos(ang), radius * Math.sin(ang));
        ctx.lineTo(radius * Math.cos(ang) - 7 * Math.cos(ang - 0.45), radius * Math.sin(ang) - 7 * Math.sin(ang - 0.45));
        ctx.moveTo(radius * Math.cos(ang), radius * Math.sin(ang));
        ctx.lineTo(radius * Math.cos(ang) - 7 * Math.cos(ang + 0.45), radius * Math.sin(ang) - 7 * Math.sin(ang + 0.45));
        ctx.stroke();
        ctx.font = '700 9px Inter, sans-serif';
        ctx.fillStyle = 'rgba(100, 140, 255, 0.5)';
        ctx.fillText('N', -3.5, -radius - 4);
        ctx.fillText('S', -3, radius + 11);
        ctx.font = '600 12px Inter, sans-serif';
        ctx.fillStyle = '#00e5ff';
        ctx.fillText('Wind', radius + 12, -4);
        ctx.font = '400 10px Inter, sans-serif';
        ctx.fillStyle = 'rgba(0, 229, 255, 0.6)';
        ctx.fillText('α_w = ' + (airfoil.windAlpha * 180 / Math.PI).toFixed(1) + '°', radius + 12, 8);
        ctx.restore();
    }

    drawStreamlines(airfoil, bounds, time) {
        const ctx = this.ctx;
        const step = 0.01;

        // Seed from the INFLOW edge so streamlines travel with the flow at any AoA.
        const vWX = Math.cos(airfoil.windAlpha);
        const vWY = Math.sin(airfoil.windAlpha);
        const W = bounds.xMax - bounds.xMin;
        const H = bounds.yMax - bounds.yMin;
        const startPoints = [];
        const lines = 35;

        if (Math.abs(vWX) >= Math.abs(vWY)) {
            const seedX = vWX >= 0 ? bounds.xMin : bounds.xMax;
            for (let i = 0; i < lines; i++) {
                const t = i / (lines - 1);
                const cy = 0.5 + 0.5 * Math.sin((t - 0.5) * Math.PI);
                startPoints.push({ x: seedX, y: bounds.yMin + H * cy });
            }
            const edgeY = vWY >= 0 ? bounds.yMin : bounds.yMax;
            for (let i = 1; i <= 18; i++) startPoints.push({ x: bounds.xMin + W * (i / 19), y: edgeY });
        } else {
            const seedY = vWY >= 0 ? bounds.yMin : bounds.yMax;
            for (let i = 0; i < lines; i++) {
                const t = i / (lines - 1);
                const cx = 0.5 + 0.5 * Math.sin((t - 0.5) * Math.PI);
                startPoints.push({ x: bounds.xMin + W * cx, y: seedY });
            }
            const edgeX = vWX >= 0 ? bounds.xMin : bounds.xMax;
            for (let i = 1; i <= 18; i++) startPoints.push({ x: edgeX, y: bounds.yMin + H * (i / 19) });
        }

        for (let i = 0; i < startPoints.length; i++) {
            let x = startPoints[i].x;
            let y = startPoints[i].y;

            // Skip seeds that begin inside the airfoil
            if (airfoil.getVelocity(x, y, 0, true).inside) continue;

            const points = [];
            const cpVals = [];

            for (let j = 0; j < 2400; j++) {
                const vel = airfoil.getVelocity(x, y, time, true);
                if (vel.inside) break;

                const pt = this.toCanvas(x, y);
                points.push({ cx: pt.x, cy: pt.y });
                cpVals.push(Math.max(-4, Math.min(1, 1 - vel.speed * vel.speed)));

                const speed = Math.max(0.001, vel.speed);
                const nx = vel.vx / speed;
                const ny = vel.vy / speed;

                // Adaptive step: use finer steps when close to the airfoil
                // to prevent hopping over the boundary
                const local = airfoil._globalToLocal(x, y);
                const zLocal = { re: local.x, im: local.y };
                const zetaApprox = C.abs(C.sub(
                    C.scale(C.add(zLocal, C.sqrt(C.sub(C.mul(zLocal, zLocal), { re: 4 * airfoil.a * airfoil.a, im: 0 }))), 0.5),
                    airfoil.center
                ));
                const nearSurface = zetaApprox < airfoil.R * 1.25;
                const adaptStep = nearSurface ? step * 0.35 : step;

                const hx = x + nx * adaptStep * 0.5;
                const hy = y + ny * adaptStep * 0.5;
                const hvel = airfoil.getVelocity(hx, hy, time, true);
                if (hvel.inside) break;

                const hspeed = Math.max(0.001, hvel.speed);
                const hnx = hvel.vx / hspeed;
                const hny = hvel.vy / hspeed;

                const nx2 = x + hnx * adaptStep;
                const ny2 = y + hny * adaptStep;

                // Final inside check before committing the step
                if (airfoil.getVelocity(nx2, ny2, time, true).inside) break;

                x = nx2;
                y = ny2;

                if (x > bounds.xMax || x < bounds.xMin || y > bounds.yMax || y < bounds.yMin) {
                    const finalPt = this.toCanvas(x, y);
                    points.push({ cx: finalPt.x, cy: finalPt.y });
                    cpVals.push(cpVals[cpVals.length - 1] ?? 0);
                    break;
                }
            }

            if (points.length < 2) continue;

            // Glow pass (wider, semi-transparent)
            ctx.lineWidth = 2.4;
            for (let k = 0; k < points.length - 1; k++) {
                const rgb = this._cpToRGB(cpVals[k]);
                ctx.strokeStyle = `rgba(${rgb[0]},${rgb[1]},${rgb[2]},0.2)`;
                ctx.beginPath();
                ctx.moveTo(points[k].cx, points[k].cy);
                ctx.lineTo(points[k + 1].cx, points[k + 1].cy);
                ctx.stroke();
            }

            // Core line (thin, fully opaque, Cp-coloured)
            ctx.lineWidth = 1.1;
            for (let k = 0; k < points.length - 1; k++) {
                const rgb = this._cpToRGB(cpVals[k]);
                ctx.strokeStyle = `rgba(${rgb[0]},${rgb[1]},${rgb[2]},0.95)`;
                ctx.beginPath();
                ctx.moveTo(points[k].cx, points[k].cy);
                ctx.lineTo(points[k + 1].cx, points[k + 1].cy);
                ctx.stroke();
            }
        }

        // Dividing streamlines from stagnation point.
        // Skipped when stagnation is at the Joukowski trailing-edge singularity
        // (theta_stag near 0/2π), which happens at AoA ≈ ±180° and would produce NaN.
        const sp = airfoil.stagnationPointLocal;
        const theta_stag = Math.PI + airfoil.alpha + airfoil.beta;
        const thetaMod = ((theta_stag % (2 * Math.PI)) + 2 * Math.PI) % (2 * Math.PI);
        const nearSingularity = thetaMod < 0.25 || thetaMod > (2 * Math.PI - 0.25);

        if (sp && !nearSingularity) {
            const cosP = Math.cos(airfoil.pitch);
            const sinP = Math.sin(airfoil.pitch);

            let zeta = C.add(airfoil.center, C.polar(airfoil.R + 0.005, theta_stag));

            // Upstream branch
            const pointsUp = [];
            let z = airfoil._joukowski(zeta);
            let gx = z.re * cosP - z.im * sinP + airfoil.xOffset;
            let gy = z.re * sinP + z.im * cosP + airfoil.yOffset;
            let pt = this.toCanvas(gx, gy);
            pointsUp.push({ cx: pt.x, cy: pt.y });

            const stepSize = 0.005;
            for (let j = 0; j < 2500; j++) {
                const zetaMC = C.sub(zeta, airfoil.center);
                const zetaMC2 = C.mul(zetaMC, zetaMC);
                const term1 = C.polar(1, -airfoil.alpha);
                const term2 = C.div(C.polar(airfoil.R * airfoil.R, airfoil.alpha), zetaMC2);
                const term3 = C.div({ re: 0, im: airfoil.Gamma / (2 * Math.PI) }, zetaMC);
                const dwdzeta = C.add(C.sub(term1, term2), term3);
                const vx = dwdzeta.re;
                const vy = -dwdzeta.im;
                const speed = Math.hypot(vx, vy);
                if (!isFinite(speed) || speed < 1e-9) break; // NaN guard at singular pts
                zeta.re -= (vx / speed) * stepSize;
                zeta.im -= (vy / speed) * stepSize;
                let dist = C.abs(C.sub(zeta, airfoil.center));
                if (dist < airfoil.R + 0.005) {
                    const ang = Math.atan2(zeta.im - airfoil.center.im, zeta.re - airfoil.center.re);
                    zeta = C.add(airfoil.center, C.polar(airfoil.R + 0.005, ang));
                }
                z = airfoil._joukowski(zeta);
                gx = z.re * cosP - z.im * sinP + airfoil.xOffset;
                gy = z.re * sinP + z.im * cosP + airfoil.yOffset;
                pt = this.toCanvas(gx, gy);
                pointsUp.push({ cx: pt.x, cy: pt.y });
                if (gx < bounds.xMin || gx > bounds.xMax) break;
            }

            // Downstream branch
            zeta = { re: airfoil.a + airfoil.center.re + 0.005, im: airfoil.center.im };
            const pointsDown = [];
            z = airfoil._joukowski(zeta);
            gx = z.re * cosP - z.im * sinP + airfoil.xOffset;
            gy = z.re * sinP + z.im * cosP + airfoil.yOffset;
            pt = this.toCanvas(gx, gy);
            pointsDown.push({ cx: pt.x, cy: pt.y });

            for (let j = 0; j < 2500; j++) {
                const zetaMC = C.sub(zeta, airfoil.center);
                const zetaMC2 = C.mul(zetaMC, zetaMC);
                const term1 = C.polar(1, -airfoil.alpha);
                const term2 = C.div(C.polar(airfoil.R * airfoil.R, airfoil.alpha), zetaMC2);
                const term3 = C.div({ re: 0, im: airfoil.Gamma / (2 * Math.PI) }, zetaMC);
                const dwdzeta = C.add(C.sub(term1, term2), term3);
                const vx = dwdzeta.re;
                const vy = -dwdzeta.im;
                const speed = Math.hypot(vx, vy);
                if (!isFinite(speed) || speed < 1e-9) break; // NaN guard
                zeta.re += (vx / speed) * stepSize;
                zeta.im += (vy / speed) * stepSize;
                let dist = C.abs(C.sub(zeta, airfoil.center));
                if (dist < airfoil.R + 0.005) {
                    const ang = Math.atan2(zeta.im - airfoil.center.im, zeta.re - airfoil.center.re);
                    zeta = C.add(airfoil.center, C.polar(airfoil.R + 0.005, ang));
                }
                z = airfoil._joukowski(zeta);
                gx = z.re * cosP - z.im * sinP + airfoil.xOffset;
                gy = z.re * sinP + z.im * cosP + airfoil.yOffset;
                pt = this.toCanvas(gx, gy);
                pointsDown.push({ cx: pt.x, cy: pt.y });
                if (gx > bounds.xMax || gy > bounds.yMax || gy < bounds.yMin) break;
            }

            ctx.save();
            ctx.lineWidth = 1.5;
            ctx.strokeStyle = 'rgba(0, 255, 255, 1.0)'; // Slightly brighter/solid for dividing line

            if (pointsUp.length > 1) {
                ctx.beginPath();
                ctx.moveTo(pointsUp[0].cx, pointsUp[0].cy);
                for (let k = 1; k < pointsUp.length - 1; k++) {
                    const xc = (pointsUp[k].cx + pointsUp[k + 1].cx) / 2;
                    const yc = (pointsUp[k].cy + pointsUp[k + 1].cy) / 2;
                    ctx.quadraticCurveTo(pointsUp[k].cx, pointsUp[k].cy, xc, yc);
                }
                ctx.lineTo(pointsUp[pointsUp.length - 1].cx, pointsUp[pointsUp.length - 1].cy);
                ctx.stroke();
            }
            if (pointsDown.length > 1) {
                ctx.beginPath();
                ctx.moveTo(pointsDown[0].cx, pointsDown[0].cy);
                for (let k = 1; k < pointsDown.length - 1; k++) {
                    const xc = (pointsDown[k].cx + pointsDown[k + 1].cx) / 2;
                    const yc = (pointsDown[k].cy + pointsDown[k + 1].cy) / 2;
                    ctx.quadraticCurveTo(pointsDown[k].cx, pointsDown[k].cy, xc, yc);
                }
                ctx.lineTo(pointsDown[pointsDown.length - 1].cx, pointsDown[pointsDown.length - 1].cy);
                ctx.stroke();
            }
            ctx.restore();
        }
    }
}

/* ============================================================
   CHART RENDERERS
   ============================================================ */
class ChartRenderer {
    constructor(canvasId, type) {
        this.canvas = document.getElementById(canvasId);
        this.ctx = this.canvas.getContext('2d');
        this.type = type;
    }
    
    _resize() {
        const rect = this.canvas.parentElement.getBoundingClientRect();
        this.w = rect.width;
        this.h = rect.height - 20;
        this.canvas.width = this.w;
        this.canvas.height = this.h;
    }

    clear() {
        this._resize();
        const ctx = this.ctx;
        ctx.clearRect(0, 0, this.w, this.h);
        
        ctx.strokeStyle = 'rgba(255, 255, 255, 0.08)';
        ctx.lineWidth = 1.0;
        ctx.strokeRect(10, 10, this.w - 25, this.h - 22);
        
        ctx.font = '500 8px Inter, sans-serif';
        ctx.fillStyle = 'rgba(255, 255, 255, 0.4)';
        
        if (this.type === 'cp') {
            ctx.strokeStyle = 'rgba(255, 255, 255, 0.03)';
            const cpScale = this.h / 14;
            for (let cpVal = -6; cpVal <= 2; cpVal += 1) {
                const cy = this.h/2 + cpVal * cpScale;
                if (cy > 10 && cy < this.h - 15) {
                    ctx.beginPath();
                    ctx.moveTo(10, cy);
                    ctx.lineTo(this.w - 15, cy);
                    ctx.stroke();
                    ctx.fillText(-cpVal, this.w - 12, cy + 3);
                }
            }
            for (let f = 0.25; f < 1.0; f += 0.25) {
                const cx = 10 + f * (this.w - 25);
                ctx.beginPath();
                ctx.moveTo(cx, 10);
                ctx.lineTo(cx, this.h - 12);
                ctx.stroke();
                ctx.fillText(f.toFixed(2), cx - 10, this.h - 3);
            }
            ctx.fillText('LE', 6, this.h - 3);
            ctx.fillText('TE', this.w - 20, this.h - 3);
        } else if (this.type === 'polar') {
            ctx.strokeStyle = 'rgba(255, 255, 255, 0.03)';
            for (let clVal = -1; clVal <= 2; clVal += 1) {
                const cy = this.h/2 - (clVal * 20);
                if (cy > 10 && cy < this.h - 15) {
                    ctx.beginPath();
                    ctx.moveTo(10, cy);
                    ctx.lineTo(this.w - 15, cy);
                    ctx.stroke();
                    ctx.fillText(clVal, this.w - 12, cy + 3);
                }
            }
            for (let aoa = -180; aoa <= 180; aoa += 60) {
                const cx = ((aoa + 180) / 360) * (this.w - 25) + 10;
                ctx.beginPath();
                ctx.moveTo(cx, 10);
                ctx.lineTo(cx, this.h - 12);
                ctx.stroke();
                ctx.fillText(aoa + '°', cx - 12, this.h - 3);
            }
        }
    }
}

/* ============================================================
   MAIN APPLICATION
   ============================================================ */
class AeroApp {
    constructor() {
        this.canvas = document.getElementById('simCanvas');
        this.renderer = new Renderer(this.canvas);
        this.cpChart = new ChartRenderer('cpChart', 'cp');
        this.polarChart = new ChartRenderer('polarChart', 'polar');
        this.airfoil = new Airfoil();

        this._updateBounds();
        this.particles = new ParticleSystem(600, this.bounds);

        this.vizMode = 'particles';
        this.showVectors = true;
        this.showPressure = true;
        this.showGrid = false;
        
        // Sweep & Probe state
        this.sweeping = false;
        this.sweepDir = 1;
        this.probePoint = null;
        
        this.frameCount = 0;
        this.lastFPSTime = performance.now();
        this.fps = 60;
        this.simTime = 0;

        document.getElementById('particleCount').textContent = this.particles.count;

        this._setupControls();
        window.addEventListener('resize', () => this._onResize());
        
        // Cache polar curve for current airfoil
        this.polarCurve = [];
    }

    _updateBounds() {
        const tl = this.renderer.toPhysical(0, 0);
        const br = this.renderer.toPhysical(this.renderer.w, this.renderer.h);
        this.bounds = { xMin: tl.x - 0.5, xMax: br.x + 0.5, yMin: br.y - 0.3, yMax: tl.y + 0.3 };
    }

    _onResize() {
        if (this.resizeTimeout) clearTimeout(this.resizeTimeout);
        this.resizeTimeout = setTimeout(() => {
            this.renderer.resize();
            this._updateBounds();
            if (this.particles) this.particles.bounds = this.bounds;
        }, 150);
    }

    _setupControls() {
        const sliders = {
            camber: { display: 'camberVal', suffix: '%', dec: 1 },
            thickness: { display: 'thicknessVal', suffix: '%', dec: 0 },
            aoa: { display: 'aoaVal', suffix: '°', dec: 1 },
            speed: { display: 'speedVal', suffix: ' m/s', dec: 0 },
            pitch: { display: 'pitchVal', suffix: '°', dec: 1 },
            xOffset: { display: 'xOffsetVal', suffix: '', dec: 1 },
            yOffset: { display: 'yOffsetVal', suffix: '', dec: 1 },
            flap: { display: 'flapVal', suffix: '°', dec: 0 },
            altitude: { display: 'altitudeVal', suffix: ' m', dec: 0 },
            turbulence: { display: 'turbulenceVal', suffix: '%', dec: 0 }
        };

        for (const [id, cfg] of Object.entries(sliders)) {
            const el = document.getElementById(id);
            el.addEventListener('input', () => {
                document.getElementById(cfg.display).textContent = parseFloat(el.value).toFixed(cfg.dec) + cfg.suffix;
                this._updateParams();
            });
        }

        document.getElementById('preset').addEventListener('change', (e) => {
            const v = e.target.value;
            const camber = parseFloat(v.slice(0, 2));
            const thickness = parseFloat(v.slice(2));
            document.getElementById('camber').value = camber;
            document.getElementById('thickness').value = thickness;
            document.getElementById('camberVal').textContent = camber.toFixed(1) + '%';
            document.getElementById('thicknessVal').textContent = thickness + '%';
            this._updateParams();
        });

        document.querySelectorAll('.viz-btn').forEach(btn => {
            btn.addEventListener('click', () => {
                document.querySelectorAll('.viz-btn').forEach(b => b.classList.remove('active'));
                btn.classList.add('active');
                this.vizMode = btn.dataset.mode;
            });
        });

        document.getElementById('showVectors').addEventListener('change', (e) => this.showVectors = e.target.checked);
        document.getElementById('showPressure').addEventListener('change', (e) => this.showPressure = e.target.checked);
        document.getElementById('showGrid').addEventListener('change', (e) => this.showGrid = e.target.checked);
        
        // Sweep AoA trigger
        document.getElementById('sweepAoA').addEventListener('change', (e) => {
            this.sweeping = e.target.checked;
        });

        // Collapsible control panel
        const panel = document.querySelector('.control-panel');
        const collapseBtn = document.getElementById('collapsePanelBtn');
        collapseBtn.addEventListener('click', () => {
            panel.classList.toggle('collapsed');
            this._onResize();
        });

        // Screenshot functionality
        document.getElementById('screenshotBtn').addEventListener('click', () => {
            this._triggerScreenshot();
        });

        // Canvas probe listener
        this.canvas.addEventListener('click', (e) => {
            const rect = this.canvas.getBoundingClientRect();
            const cx = e.clientX - rect.left;
            const cy = e.clientY - rect.top;
            
            const phys = this.renderer.toPhysical(cx * (window.devicePixelRatio || 1), cy * (window.devicePixelRatio || 1));
            
            if (this.airfoil.getVelocity(phys.x, phys.y).inside) {
                this.probePoint = null;
                document.getElementById('canvasProbe').style.display = 'none';
            } else {
                this.probePoint = { cx, cy, x: phys.x, y: phys.y };
                this._updateProbeTooltip();
            }
        });

        // Keyboard Shortcuts
        window.addEventListener('keydown', (e) => {
            const aoaSld = document.getElementById('aoa');
            if (e.key === 'ArrowUp') {
                aoaSld.value = Math.min(25, parseFloat(aoaSld.value) + 0.5);
                aoaSld.dispatchEvent(new Event('input'));
            } else if (e.key === 'ArrowDown') {
                aoaSld.value = Math.max(-20, parseFloat(aoaSld.value) - 0.5);
                aoaSld.dispatchEvent(new Event('input'));
            } else if (e.key.toLowerCase() === 'p') {
                this._triggerVizMode('particles');
            } else if (e.key.toLowerCase() === 's') {
                this._triggerVizMode('streamlines');
            } else if (e.key.toLowerCase() === 't') {
                this._triggerVizMode('pressure');
            }
        });
    }

    _triggerVizMode(mode) {
        document.querySelectorAll('.viz-btn').forEach(btn => {
            btn.classList.toggle('active', btn.dataset.mode === mode);
        });
        this.vizMode = mode;
    }

    _triggerScreenshot() {
        const link = document.createElement('a');
        link.download = `AeroSim_Capture_${Date.now()}.png`;
        link.href = this.canvas.toDataURL('image/png');
        link.click();
    }

    _updateProbeTooltip() {
        if (!this.probePoint) return;
        const p = this.probePoint;
        const vel = this.airfoil.getVelocity(p.x, p.y, this.simTime);
        const Cp = 1 - vel.speed * vel.speed;
        
        const tooltip = document.getElementById('canvasProbe');
        tooltip.style.left = `${p.cx + 15}px`;
        tooltip.style.top = `${p.cy + 15}px`;
        tooltip.style.display = 'block';
        
        tooltip.innerHTML = `
            <div class="probe-title">CFD Probe</div>
            <div class="probe-row"><span>Position (X/Y):</span><span class="probe-val">${p.x.toFixed(2)}, ${p.y.toFixed(2)}</span></div>
            <div class="probe-row"><span>Velocity (m/s):</span><span class="probe-val">${(vel.speed * this.airfoil.windSpeed).toFixed(1)}</span></div>
            <div class="probe-row"><span>Pressure (Cp):</span><span class="probe-val">${Cp.toFixed(3)}</span></div>
        `;
    }

    _updateParams() {
        const c = parseFloat(document.getElementById('camber').value);
        const t = parseFloat(document.getElementById('thickness').value);
        const aoa = parseFloat(document.getElementById('aoa').value);
        const pitch = parseFloat(document.getElementById('pitch').value);
        const xOffset = parseFloat(document.getElementById('xOffset').value);
        const yOffset = parseFloat(document.getElementById('yOffset').value);
        const speed = parseFloat(document.getElementById('speed').value);
        const flap = parseFloat(document.getElementById('flap').value);
        const altitude = parseFloat(document.getElementById('altitude').value);
        const turbulence = parseFloat(document.getElementById('turbulence').value);
        
        const shapeChanged = c !== this.airfoil.camberPercent || t !== this.airfoil.thicknessPercent || speed !== this.airfoil.windSpeed || flap !== this.airfoil.flapDeg;
        
        this.airfoil.setParams(c, t, aoa, pitch, xOffset, yOffset, speed, flap, altitude, turbulence);
        
        if (shapeChanged || this.polarCurve.length === 0) {
            this._computePolar();
        }
        this._updateDashboard();
    }
    
    _computePolar() {
        this.polarCurve = [];
        const dummy = new Airfoil();
        for(let a = -180; a <= 180; a += 5) {
            dummy.setParams(this.airfoil.camberPercent, this.airfoil.thicknessPercent, a, 0, 0, 0, this.airfoil.windSpeed, this.airfoil.flapDeg, this.airfoil.altitude, this.airfoil.turbulence * 100);
            this.polarCurve.push({ windAoA: a, alpha: dummy.alpha, Cl: dummy.Cl, Cd: dummy.Cd });
        }
    }

    _updateDashboard() {
        const V = this.airfoil.windSpeed;
        const chord = Math.max(this.airfoil.chord * 0.5, 0.5);
        const S = chord;
        const q = 0.5 * this.airfoil.rho * V * V;
        const lift = q * S * this.airfoil.Cl;
        const drag = q * S * this.airfoil.Cd;

        document.getElementById('clValue').textContent = this.airfoil.Cl.toFixed(3);
        document.getElementById('cdValue').textContent = this.airfoil.Cd.toFixed(4);
        document.getElementById('ldValue').textContent = this.airfoil.LD.toFixed(1);
        document.getElementById('cmValue').textContent = this.airfoil.Cm.toFixed(3);
        
        document.getElementById('liftForce').textContent = this._fmtForce(lift) + (lift < 0 ? ' ▼' : ' ▲');
        document.getElementById('dragForce').textContent = this._fmtForce(drag);

        document.getElementById('machValue').textContent = this.airfoil.mach.toFixed(3);
        document.getElementById('reValue').textContent = this._fmtNum(this.airfoil.reValue);

        document.getElementById('clBar').style.width = Math.min(Math.abs(this.airfoil.Cl) / 2.5 * 100, 100) + '%';
        document.getElementById('cdBar').style.width = Math.min(this.airfoil.Cd / 0.08 * 100, 100) + '%';

        const sc = document.getElementById('stallCard');
        const sv = document.getElementById('stallValue');
        if (this.airfoil.stalled) {
            sc.className = 'metric stall-card warning';
            sc.dataset.accent = 'red';
            sv.textContent = '⚠ STALL';
        } else if (Math.abs(this.airfoil.alpha * 180 / Math.PI) > 10) {
            sc.className = 'metric stall-card caution';
            sc.dataset.accent = 'amber';
            sv.textContent = 'CAUTION';
        } else {
            sc.className = 'metric stall-card';
            sc.dataset.accent = 'green';
            sv.textContent = 'STABLE';
        }
    }

    _fmtForce(f) {
        const absF = Math.abs(f);
        if (absF >= 1e6) return (f / 1e6).toFixed(1) + ' MN';
        if (absF >= 1e3) return (f / 1e3).toFixed(1) + ' kN';
        return f.toFixed(1) + ' N';
    }

    _fmtNum(n) {
        if (n >= 1e9) return (n / 1e9).toFixed(1) + 'B';
        if (n >= 1e6) return (n / 1e6).toFixed(2) + 'M';
        if (n >= 1e3) return (n / 1e3).toFixed(1) + 'k';
        return n.toFixed(0);
    }
    
    _drawCharts(cpData) {
        this.cpChart.clear();
        const cCtx = this.cpChart.ctx;
        cCtx.beginPath();
        cCtx.strokeStyle = '#00e5ff'; // Upper
        let first = true;
        
        const leX = this.airfoil.leadingEdge.x;
        const chord = this.airfoil.chord;

        const cpScale = this.cpChart.h / 14;
        for (const p of cpData) {
            if (p.isUpper) {
                const cx = 10 + (p.localX - leX) / chord * (this.cpChart.w - 25);
                const cy = this.cpChart.h/2 + p.Cp * cpScale;
                if (first) { cCtx.moveTo(cx, cy); first = false; } 
                else cCtx.lineTo(cx, cy);
            }
        }
        cCtx.stroke();
        
        cCtx.beginPath();
        cCtx.strokeStyle = '#ff1744'; // Lower
        first = true;
        for (const p of cpData) {
            if (!p.isUpper) {
                const cx = 10 + (p.localX - leX) / chord * (this.cpChart.w - 25);
                const cy = this.cpChart.h/2 + p.Cp * cpScale;
                if (first) { cCtx.moveTo(cx, cy); first = false; } 
                else cCtx.lineTo(cx, cy);
            }
        }
        cCtx.stroke();
        
        // Polar Chart
        this.polarChart.clear();
        const pCtx = this.polarChart.ctx;
        pCtx.beginPath();
        pCtx.strokeStyle = '#7c4dff';
        first = true;
        for(const p of this.polarCurve) {
            const cx = ((p.windAoA + 180) / 360) * (this.polarChart.w - 25) + 10;
            const cy = this.polarChart.h/2 - (p.Cl * 20);
            if (first) { pCtx.moveTo(cx, cy); first = false; } 
            else pCtx.lineTo(cx, cy);
        }
        pCtx.stroke();
        
        // Current point (AoA dot)
        const curWindAoA = this.airfoil.windAlpha * 180 / Math.PI;
        const curCx = ((curWindAoA + 180) / 360) * (this.polarChart.w - 25) + 10;
        const curCy = this.polarChart.h/2 - (this.airfoil.Cl * 20);
        
        pCtx.beginPath();
        pCtx.arc(curCx, curCy, 4.5, 0, Math.PI*2);
        pCtx.fillStyle = '#00e676';
        pCtx.shadowColor = '#00e676';
        pCtx.shadowBlur = 6;
        pCtx.fill();
        pCtx.shadowBlur = 0;
    }

    _animate() {
        // requestAnimationFrame is queued FIRST so the loop never dies,
        // even if a rendering error is thrown below.
        requestAnimationFrame(() => this._animate());

        const now = performance.now();
        this.frameCount++;
        if (now - this.lastFPSTime > 1000) {
            document.getElementById('fpsCounter').textContent = Math.round(this.frameCount * 1000 / (now - this.lastFPSTime));
            this.frameCount = 0;
            this.lastFPSTime = now;
        }

        try {
            const dt = 0.028;
            this.simTime += dt;

            // Sweep AoA animation
            if (this.sweeping) {
                const aoaSld = document.getElementById('aoa');
                let val = parseFloat(aoaSld.value);
                val += this.sweepDir * 0.5;
                if (val >= 180) { val = 180; this.sweepDir = -1; }
                else if (val <= -180) { val = -180; this.sweepDir = 1; }
                aoaSld.value = val;
                document.getElementById('aoaVal').textContent = val.toFixed(1) + '°';
                this._updateParams();
            }

            const cpData = this.airfoil.getSurfacePressure();

            if (this.vizMode === 'particles') {
                this.particles.update(this.airfoil, dt, this.simTime);
            }

            this.renderer.clear();
            if (this.showGrid) this.renderer.drawGrid();

            if (this.vizMode === 'particles') {
                this.renderer.drawParticles(this.particles);
            } else if (this.vizMode === 'pressure') {
                this.renderer.drawPressureFieldSmooth(this.airfoil, 0);
            } else if (this.vizMode === 'streamlines') {
                this.renderer.drawStreamlines(this.airfoil, this.bounds, 0);
            } else if (this.vizMode === 'vorticity') {
                this.renderer.drawVorticityFieldSmooth(this.airfoil, this.simTime);
            }

            this.renderer.drawAirfoil(this.airfoil, this.showPressure, cpData, this.simTime);
            if (this.showVectors) this.renderer.drawForceVectors(this.airfoil);
            this.renderer.drawInfoOverlay(this.airfoil);
            this.renderer.drawWindIndicator(this.airfoil);

            this._drawCharts(cpData);
            if (this.probePoint) this._updateProbeTooltip();
        } catch (e) {
            // Silently swallow per-frame errors so the loop keeps running.
            // Uncomment below to debug: console.error('AeroSim frame error:', e);
        }
    }

    start() {
        this._updateParams();
        this._animate();
    }
}

window.addEventListener('DOMContentLoaded', () => {
    const app = new AeroApp();
    app.start();
});
