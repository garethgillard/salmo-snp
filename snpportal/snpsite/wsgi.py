"""WSGI entry point of the snpsite project (gunicorn in the Docker image: deploy/server.sh)."""
import os

from django.core.wsgi import get_wsgi_application

os.environ.setdefault("DJANGO_SETTINGS_MODULE", "snpsite.settings")
application = get_wsgi_application()
