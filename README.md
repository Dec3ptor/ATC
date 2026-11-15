# ATC

A static web app that shows live aircraft on a map around an airport, with links to that airport's ATC radio feeds. No build step and no API keys.

## Hosting on GitHub Pages

In the repository's **Settings → Pages**, choose **Deploy from a branch**, pick the branch and the `/ (root)` folder, and save.

## How planes are shown

With no setup, the map is [adsb.lol](https://adsb.lol)'s public live map (it runs [tar1090](https://github.com/wiedehopf/tar1090)), shown in a frame and centred on the airport you pick. Tap a plane there for its details.

## Plane data relay

Optional. With a relay the app draws its own map and a traffic list sorted by distance. The free plane-data services don't let a web page on another site read their responses, so the app's own requests have to go through a small relay. Cloudflare's free plan (100,000 requests a day) is far more than one person needs.

1. Sign up at https://dash.cloudflare.com (free, no card).
2. Go to **Workers & Pages → Create → Worker**, start from the "Hello World" example, name it `atc-relay`, and deploy.
3. Click **Edit code**, replace everything with the contents of [`relay/worker.js`](relay/worker.js), and deploy again.
4. Copy the worker's address (it looks like `https://atc-relay.yourname.workers.dev`).
5. Either paste it into the app's **About** tab (saved on that device), or put it in [`config.js`](config.js) and commit so every device uses it.

The relay only forwards to the three plane-data hosts listed at the top of `relay/worker.js`.

## Running locally

```bash
python3 -m http.server 8000
```

Then open http://localhost:8000.

## Data

- Aircraft positions: adsb.lol's embedded map by default; with a relay, adsb.lol, adsb.fi and OpenSky Network, tried in that order until one answers. All are free for personal, non-commercial use and have no uptime guarantee.
- Map: OpenStreetMap.
- Radio: LiveATC.net feeds open on their own site, because LiveATC does not allow other apps to embed its streams. The Radio tab can also play a stream URL you supply yourself.
