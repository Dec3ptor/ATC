# ATC

A static web app that shows live aircraft on a map around an airport, with links to that airport's ATC radio feeds. No build step, no API keys, no server.

## Hosting on GitHub Pages

In the repository's **Settings → Pages**, choose **Deploy from a branch**, pick the branch and the `/ (root)` folder, and save.

## Running locally

```bash
python3 -m http.server 8000
```

Then open http://localhost:8000.

## Data

- Aircraft positions: airplanes.live, adsb.lol, adsb.fi and OpenSky Network, tried in that order until one answers. All are free for personal, non-commercial use and have no uptime guarantee.
- Map: OpenStreetMap.
- Radio: LiveATC.net feeds open on their own site, because LiveATC does not allow other apps to embed its streams. The Radio tab can also play a stream URL you supply yourself.
