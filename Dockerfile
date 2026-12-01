FROM ghcr.io/prefix-dev/pixi:0.69.0 AS build
WORKDIR /app
COPY pyproject.toml pixi.lock ./
RUN pixi install --locked -e dashboard
COPY db db
COPY 01_allergen_reference/allergen_metadata.csv 01_allergen_reference/
COPY 05_dashboard 05_dashboard
# include the fake dev database so the app has something to show until DATABASE_URL is set
RUN pixi run --locked -e dashboard fake-db
RUN pixi shell-hook --locked -e dashboard -s bash > /shell-hook.sh && echo 'exec "$@"' >> /shell-hook.sh

FROM ubuntu:24.04
WORKDIR /app
COPY --from=build /app/.pixi/envs/dashboard /app/.pixi/envs/dashboard
COPY --from=build /shell-hook.sh /shell-hook.sh
COPY --from=build /app/db /app/db
COPY --from=build /app/05_dashboard /app/05_dashboard
WORKDIR /app/05_dashboard
ENV PORT=8080
EXPOSE 8080
ENTRYPOINT ["/bin/bash", "/shell-hook.sh"]
CMD ["sh", "-c", "streamlit run app/Home.py --server.port=$PORT --server.address=0.0.0.0 --server.headless=true"]
