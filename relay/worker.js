// Cloudflare Worker that relays requests to the free aircraft-data APIs and
// adds the header browsers need to read the response from another site.
// It only forwards to the hosts listed here.
const UPSTREAMS = ["api.adsb.lol", "opendata.adsb.fi", "opensky-network.org"];

const CORS = { "Access-Control-Allow-Origin": "*" };

export default {
  async fetch(request) {
    if (request.method === "OPTIONS") return new Response(null, { headers: CORS });
    if (request.method !== "GET") return new Response("GET only", { status: 405, headers: CORS });

    let target;
    try {
      target = new URL(new URL(request.url).searchParams.get("url"));
    } catch {
      return new Response("Add ?url=<address to fetch>", { status: 400, headers: CORS });
    }
    if (target.protocol !== "https:" || !UPSTREAMS.includes(target.hostname)) {
      return new Response("Host not allowed", { status: 403, headers: CORS });
    }

    const upstream = await fetch(target, { headers: { Accept: "application/json" } });
    return new Response(upstream.body, {
      status: upstream.status,
      headers: {
        ...CORS,
        "Content-Type": upstream.headers.get("Content-Type") || "application/json",
        "Cache-Control": "no-store",
      },
    });
  },
};
