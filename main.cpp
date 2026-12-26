#include "raylib.h"

int main() {
    InitWindow(1000, 700, "SYNCHRO Physics Engine");
    SetTargetFPS(60);

    while (!WindowShouldClose()) {
        BeginDrawing();

        ClearBackground(Color{8, 14, 25, 255});

        DrawText("SYNCHRO", 40, 40, 45, SKYBLUE);
        DrawText("Relativistic Physics Engine",
                 42, 100, 22, LIGHTGRAY);

        DrawCircleLines(500, 370, 200, DARKGRAY);
        DrawCircle(700, 370, 8, SKYBLUE);

        DrawText("SYSTEM ONLINE", 40, 650, 20, GREEN);

        EndDrawing();
    }

    CloseWindow();
    return 0;
}