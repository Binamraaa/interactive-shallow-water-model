// The five lessons and the teacher notes. tests/lessons.test.js runs every lesson and checks
// that what the text says really happens, so change the numbers here and there together.
(function (root) {
    const HOUR = 3600, DAY = 86400;
    const internal = { dT: 600 };

    const LESSONS = [
        {
            title: 'A hill of water that stays up',
            settings: { ...internal, rotationScheme: 'Uniform', meanLatitude: 45 },
            marker: [20, 20], scale: 1, duration: 3 * DAY,
            question: 'A hill of water sits in the middle of the ocean, halfway between the equator and the North Pole. What will it look like after 3 days?',
            options: ['Flat: it spreads out and disappears', 'Lower, but still a hill', 'A hole: it sinks below level'],
            answer: 1,
            look: 'Watch the height at the white dot, on top of the hill. Then turn your eyes to the flow around the hill. Which way does it go?',
            result: 'The hill loses about a fifth of its height in ripples, then stays. Water circles it clockwise.',
            why: 'The water starts to run downhill, but Earth\'s spin bends it to the right. It keeps bending until it runs around the hill instead of down it. The slope pushes out, the spin pushes in, and the two balance.',
            maths: 'f × v = g × slope. This is called geostrophic balance.',
            world: 'Rings of warm water break off the Gulf Stream and spin across the Atlantic for months without flattening. Winds circle areas of high pressure in the same way.',
            compare: {
                button: 'Try it at the equator', change: { meanLatitude: 0 },
                result: 'With no bending from the spin, the hill collapses in half a day and its waves run back and forth. The dashed line is the first run.',
            },
            teacher: {
                teaches: 'On a spinning planet, water and air flow around highs and lows instead of straight from high to low.',
                asks: [
                    ['Why does the water not simply run downhill?', 'It starts to, but the spin bends it to the right (in the Northern Hemisphere) until it runs around the hill.'],
                    ['Which way would the water circle in the Southern Hemisphere?', 'Anticlockwise, because the bend is to the left there. Check it in Explore with Place on Earth at 45° S.'],
                    ['Why does the hill collapse at the equator?', 'The sideways bend is zero there, so nothing balances the slope.'],
                ],
            },
        },
        {
            title: 'Deeper water, faster waves',
            settings: { ncol: 64, dX: 20, dT: 35, G: 9.8, HBackground: 1000, rotationScheme: 'Off', initialPerturbation: 'Flat' },
            waves: [[32, 16, 1]], marker: [32, 40], scale: 0.5, duration: 1.5 * HOUR,
            question: 'A tsunami starts in water 1000 m deep. The white dot is 480 km away. If the water were 4 times as deep, how long would the wave take to get there?',
            options: ['The same time', 'Half the time', 'A quarter of the time'],
            answer: 1,
            look: 'Watch the ring spread out. On the height graph, find the time when the first crest reaches the white dot.',
            result: 'In 1000 m of water, the crest reaches the dot after about 75 minutes. Now run the deeper ocean to test your prediction.',
            why: 'In a long wave the whole depth of water moves together, and deeper water passes the push along faster. The speed goes with the square root of the depth, so 4 times the depth gives 2 times the speed.',
            maths: 'speed = √(g × depth): √(9.8 × 1000) = 99 m/s, and √(9.8 × 4000) = 198 m/s.',
            world: 'In the deep ocean a tsunami travels at about 700 km/h, as fast as a passenger jet. Near the coast the water is shallow, so it slows down and grows taller. This model has a flat bottom, so it cannot show that last part.',
            compare: {
                button: 'Try it 4000 m deep', change: { HBackground: 4000 },
                result: 'The crest now arrives after about 37 minutes, half the time. The dashed line is the first run.',
            },
            teacher: {
                teaches: 'The speed of a long wave depends on the depth of the water, not on how big the wave is.',
                asks: [
                    ['How deep must the water be for waves 3 times as fast as at 1000 m?', '9 times as deep, 9000 m, because speed goes with the square root of depth.'],
                    ['A tsunami crosses 3600 km of ocean 4000 m deep. How long do people have?', 'About 5 hours: 3600 km ÷ 713 km/h.'],
                    ['Does a taller wave get there sooner in this model?', 'No. The model is linear, so height makes no difference to speed.'],
                ],
            },
        },
        {
            title: 'Waves that hug the coast',
            settings: { ...internal, dT: 400, rotationScheme: 'Uniform', meanLatitude: 45, horizontalWrap: 'walls', initialPerturbation: 'Flat' },
            waves: [[0, 20, 1]], marker: [20, 0], scale: 0.5, duration: 4 * DAY,
            question: 'This sea has a coast on all four sides. Water piles up at the middle of the north coast. Where will the pile go?',
            options: ['Straight out into the middle of the sea', 'Along the coast to the west', 'Along the coast to the east'],
            answer: 1,
            look: 'Follow the highest water. How far from the coast does it reach? The white dot is on the west coast: when does the wave pass it?',
            result: 'The pile runs west along the north coast, turns the corner, and passes the white dot on the west coast after about 2 and a half days. The middle of the sea hardly moves.',
            why: 'The spin bends moving water to the right. A wave with the coast on its right is pressed against that coast and cannot spread out to sea. So in the Northern Hemisphere it goes around the sea anticlockwise.',
            maths: 'The wave fades out from the coast over about √(g × depth) ÷ f, here 10 km. It is called a Kelvin wave.',
            world: 'The tide moves around the North Sea like this, anticlockwise with the coast on its right. Similar waves cross the Pacific along the equator before an El Niño.',
            compare: {
                button: 'Try it in the Southern Hemisphere', change: { meanLatitude: -45 },
                result: 'Now the bend is to the left, so the wave keeps the coast on its left and sets off east. It has not reached the white dot on the west coast.',
            },
            teacher: {
                teaches: 'Spin and a coast together trap waves, which then travel in one direction only.',
                asks: [
                    ['Which side is the coast on, seen from the moving wave?', 'The right in the Northern Hemisphere, the left in the Southern.'],
                    ['Would the wave hug the coast without spin?', 'No. In Explore, set Place on Earth to 0° and choose solid walls: waves spread out in all directions.'],
                    ['Why might high tide come at different times along one coast?', 'The tide travels along the coast as a wave, so it reaches each harbour in turn.'],
                ],
            },
        },
        {
            title: 'Slow waves that drift west',
            settings: { ...internal },
            marker: [20, 20], mark: [20, 20], scale: 1, duration: 10 * DAY,
            question: 'Here the effect of Earth\'s spin grows stronger toward the north, as it does on the real Earth. After the first ripples leave, what will the hill do?',
            options: ['Stay where it is', 'Drift west', 'Drift east'],
            answer: 1,
            look: 'The dashed ring marks where the hill started. Watch where its centre goes.',
            result: 'After 10 days the hill has drifted about 60 km west.',
            why: 'Water circles the hill clockwise: west on its south side, east on its north side. Where the spin is weaker, in the south, the flow is stronger. More water arrives on the west side than leaves it, so the hill builds up in the west and drains in the east.',
            maths: 'drift ≈ β × g × depth ÷ f², where β is how fast f grows northward. These are Rossby waves.',
            world: 'Satellites see hills of water only centimetres high crossing the Pacific westward over months and years. Giant waves in the jet stream, which steer our weather, work the same way. This model makes the change in spin much stronger than on Earth, so you see it in seconds.',
            compare: {
                button: 'Try the same spin everywhere', change: { rotationScheme: 'Uniform' },
                result: 'The hill stays inside its ring. It is the change in spin from south to north that makes it drift.',
            },
            teacher: {
                teaches: 'Because the effect of the spin changes with latitude, large slow waves drift west.',
                asks: [
                    ['Would the hill drift east in the Southern Hemisphere?', 'No, west again. Both the bend and the direction in which it grows are reversed.'],
                    ['What part of this lesson is exaggerated?', 'The change in spin across the map. With Earth\'s real change, the hill would move only a few kilometres in 10 days, too little to notice.'],
                    ['Why do weather forecasters care about these waves?', 'Bends in the jet stream are waves of this kind, and they decide where storms go.'],
                ],
            },
        },
        {
            title: 'Wind, and currents like the Gulf Stream',
            settings: { ...internal, horizontalWrap: 'walls', initialPerturbation: 'Flat', windScheme: 'Curled' },
            marker: [20, 2], scale: 10, duration: 30 * DAY,
            question: 'The wind blows east over the north half of this closed sea and west over the south half. After a month, where will the current be fastest?',
            options: ['Near the west coast', 'In the middle', 'Near the east coast'],
            answer: 0,
            look: 'Watch a hill of water build up. Which side does it lean to, and where are the flow arrows longest?',
            result: 'The water turns clockwise, and the hill is pressed against the west coast. The current there is more than 20 times faster than near the east coast.',
            why: 'The wind keeps turning the water, and slow waves carry the hill west, as in lesson 4. It piles up against the west coast, where the slope is steep, and a steep slope means a fast, narrow current.',
            maths: 'f × v = g × slope: the steeper the slope, the faster the flow v.',
            world: 'The Gulf Stream along North America and the Kuroshio along Japan are fast, narrow currents on the west side of their oceans. The model exaggerates the change in spin, so its sea is small and quick.',
            compare: {
                button: 'Try the same spin everywhere', change: { rotationScheme: 'Uniform' },
                result: 'The water still turns clockwise, but now the hill sits in the middle and both sides are equally fast.',
            },
            teacher: {
                teaches: 'Wind turns whole oceans, and the change in spin with latitude pushes the fast current to the west side.',
                asks: [
                    ['Which winds do this to the real Atlantic?', 'The westerlies blow east in the north, and the trade winds blow west in the south.'],
                    ['Why is Britain warmer than Canada at the same latitude?', 'Mostly because westerly winds bring mild ocean air. The Gulf Stream and its extension help by carrying heat north and east.'],
                    ['What would change with no wind?', 'Friction would slowly stop the water and the hill would flatten.'],
                ],
            },
        },
    ];

    if (typeof module !== 'undefined' && module.exports) module.exports = { LESSONS };
    else root.Lessons = { LESSONS };
})(typeof window !== 'undefined' ? window : globalThis);
