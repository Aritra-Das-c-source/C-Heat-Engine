#include <stdio.h>
#include <stdlib.h>
#define SDL_MAIN_USE_CALLBACKS 1
#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>

static SDL_Window *window = NULL;
static SDL_Renderer *renderer = NULL;
int m = 150, n = 150, cell = 4;
float r = 0.15;
float *T = NULL;
float *next = NULL;

#define IDX(i,j) ((i)*n + (j))

void init(float *T, int m, int n)
{
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {T[IDX(i,j)] = 0;}
    }
    //for (int i = 0; i < m; i++) {T[IDX(i,0)] = 1;}
    //for (int i = 0; i < m; i++) {T[IDX(i,n-1)] = 1;}
    //for (int j = 0; j < n; j++) {T[IDX(0,j)] = 1;}
    //for (int j = 0; j < n; j++) {T[IDX(m-1,j)] = 1;}
    T[IDX(m/2,n/2)] = 1;
}

void step(float r, float *T, float *next, int m, int n)
{
    for (int i = 1; i < m - 1; i++) {
        for (int j = 1; j < n - 1; j++) {
            next[IDX(i,j)] = T[IDX(i,j)] + r * (T[IDX(i+1,j)] + T[IDX(i-1,j)] + T[IDX(i,j+1)] + T[IDX(i,j-1)] - 4 * T[IDX(i,j)]);
        }
    }
}

void print_mesh(float *T, int m, int n)
{
    printf("Temp:\n");
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {
            printf("%5.2f", T[IDX(i,j)]);
        }
        printf("\n");
    }
}

void render_mesh(SDL_Renderer *renderer, float *T, int m, int n)
{
    for (int i = 0; i < m; i++) {
        for (int j = 0; j < n; j++) {
            int red = 255 * T[IDX(i,j)];
            int blue =  255 * (1 - T[IDX(i,j)]);
            SDL_SetRenderDrawColor(renderer, red, 0, blue, SDL_ALPHA_OPAQUE);
            SDL_FRect rect = { i*cell, (n - j - 1)*cell, cell, cell };
            SDL_RenderFillRect(renderer, &rect);
        }
    }
    SDL_SetRenderDrawColor(renderer, 0, 0, 0, SDL_ALPHA_OPAQUE);
}

SDL_AppResult SDL_AppInit(void **appstate, int argc, char *argv[])
{
    SDL_SetAppMetadata("Example Renderer Clear", "1.0", "com.example.renderer-clear");

    if (!SDL_Init(SDL_INIT_VIDEO)) {
        SDL_Log("Couldn't initialize SDL: %s", SDL_GetError());
        return SDL_APP_FAILURE;
    }

    if (!SDL_CreateWindowAndRenderer("examples/renderer/clear", cell * m, cell * n, SDL_WINDOW_RESIZABLE, &window, &renderer)) {
        SDL_Log("Couldn't create window/renderer: %s", SDL_GetError());
        return SDL_APP_FAILURE;
    }
    SDL_SetRenderLogicalPresentation(renderer, cell * m, cell * n, SDL_LOGICAL_PRESENTATION_LETTERBOX);

    if (r > 0.25) {
        printf("Unstable r!");
        exit(1);
    }
    T = malloc(m * n * sizeof(float));
    next = malloc(m * n * sizeof(float));
    init(T, m, n);
    init(next, m, n);

    return SDL_APP_CONTINUE;
}

SDL_AppResult SDL_AppEvent(void *appstate, SDL_Event *event)
{
    if (event->type == SDL_EVENT_QUIT) {
        return SDL_APP_SUCCESS;
    }
    return SDL_APP_CONTINUE;
}

SDL_AppResult SDL_AppIterate(void *appstate)
{
    SDL_RenderClear(renderer);
    step(r, T, next, m, n);
    float *temp = T;
    T = next;
    next = temp;
    render_mesh(renderer, T, m, n);
    SDL_RenderPresent(renderer);
    return SDL_APP_CONTINUE;
}

void SDL_AppQuit(void *appstate, SDL_AppResult result)
{

}