# AeroSim — Real-Time Aerodynamics Simulator

An interactive, real-time aerodynamics simulator for the browser. Visualize flow, analyze pressure, and experiment with different airfoil profiles dynamically.

## Features

- **Real-Time Flow Visualization**: View the aerodynamics simulation using multiple modes, including particles, streamlines, pressure, and vorticity.
- **Airfoil Customization**: Select from built-in NACA airfoil presets or tweak individual parameters like camber, thickness, pitch angle, and flap deflection.
- **Adjustable Flow Conditions**: Modify wind speed, angle of attack, altitude, and turbulence on the fly to see how the flow reacts.
- **Live Metrics Dashboard**: Get instant readouts for Lift Coefficient (Cl), Drag Coefficient (Cd), L/D Ratio, Lift and Drag forces, Mach number, Reynolds number, and flight status.
- **Interactive Charts**: Observe real-time plots for Pressure Coefficient (Cp) and Polar Diagrams (Cl vs α).
- **Export Capabilities**: Easily export the simulation canvas as a PNG screenshot.

## Project Structure

- `index.html`: The main user interface with responsive controls, charts, and simulation canvas.
- `app.js`: Core physics, math computations, and rendering logic for the simulator.
- `style.css`: Styling for the modern, dark-themed control panels and dashboard.

## How to Run

1. Clone or download this repository.
2. Open `index.html` in any modern web browser.
3. Use the control panel on the right to tweak the airfoil shape and flow conditions, and observe the simulation changes in real-time.

## Technologies Used

- HTML5 Canvas for real-time graphics rendering.
- Vanilla JavaScript for simulation logic and UI interaction.
- CSS3 for responsive layout and styling.
