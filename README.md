# Fairway Cam

iPhone golf shot tracker that runs in Safari (the camera needs https, so use the GitHub Pages address). After the first visit it works offline.

- `index.html` – live tracker. Measured: ball speed, launch angle (face-on), start direction and curve (behind). Estimated: spin, carry, apex, 3D flight with sidespin slider.
- `spin.html` – Spin Lab: backspin from a 240 fps slo-mo clip of a ball marked with a belt line.
- `core.js` – shared flight physics (Lyu 2018 lift fit, Reynolds-dependent drag, 3D Magnus with spin axis) and the Kalman ball tracker.
- `sw.js`, `manifest.webmanifest`, icons – offline support and Add to Home Screen.

## Credits and references
Aerodynamic formulas follow the functional forms used by the open-source opengolfcoach crate (lift: Lyu et al. 2018; Bearman & Harvey 1976). Ideas for spin-axis work came from PiTrac.
